#pragma once
// Lower and upper bounds that order and prune the exact searches. Upper bounds
// are concrete feasible histories (upper_bound_with_wgd); lower bounds relax the capped L_LOH
// at segment boundaries (tables in chromosome_constants.hpp, made by tools/generate_chromosome_bound.py).
// The tables are for the capped doubling; they stay admissible for the uncapped one, whose
// histories are a subset of the capped histories at the same cost.
// The model with x2 gains (B = A S A S A) has its own tables (END_PASSES, EDGE_PASSES): its
// histories can be cheaper, so the stock tables are not lower bounds for it.
// Branches are the 3x3 combinations of WGD counts on the two sides of a join or pair score.

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "types.hpp"
#include "fst_operations.hpp"
#include "search.hpp"
#include "chromosome_constants.hpp"

// end / edge: a pair of branches from a common ancestor, row 3 * k + j (9 rows).
// directed = true: one branch parent -> child, row = its number of WGDs (3 rows), index
// parent state * 81 + child state; 255 = the branch is impossible.
struct BoundTables {
    const unsigned char (*end)[9 * 9];
    const unsigned char (*edge)[81 * 81];
};
static BoundTables bound_tables(const Model &m, bool directed = false) {
    if (directed)
        return m.x2_gain
            ? BoundTables{chromosome_bound::END_DIRECTED_PASSES, chromosome_bound::EDGE_DIRECTED_PASSES}
            : BoundTables{chromosome_bound::END_DIRECTED, chromosome_bound::EDGE_DIRECTED};
    if (m.x2_gain)
        return {chromosome_bound::END_PASSES, chromosome_bound::EDGE_PASSES};
    return {chromosome_bound::END, chromosome_bound::EDGE};
}

// "K" or "D", the WGD counts, then the two strings. K(x,y) with (k,j) equals K(y,x) with
// (j, k), so undirected keys are stored in one order only: x <= y.
static std::string score_key(std::string x, std::string y, int k, int j, bool directed) {
    if (!directed && (x > y || (x == y && k > j))) {
        std::swap(x, y);
        std::swap(k, j);
    }
    return std::string(directed ? "D" : "K") + char('0' + k) + char('0' + j) + x + ":" + y;
}

// Store one EXACT score. Never store a search that stopped at its cap: "nothing within the
// cap" is not "impossible". The cache now lives across matrix rows, so bound both the number
// of entries and the bytes of key text: when full, forget everything and start again.
// Clearing only forgets exact answers; results never change.
static void cache_score(Model &m, std::string key, double value) {
    constexpr size_t max_entries = 65536, max_key_bytes = 8 << 20;
    if (key.size() > max_key_bytes)
        return;
    if (m.chromosome_scores.size() >= max_entries ||
        m.score_key_bytes + key.size() > max_key_bytes) {
        m.chromosome_scores.clear();
        m.score_key_bytes = 0;
    }
    auto inserted = m.chromosome_scores.emplace(std::move(key), value);
    if (inserted.second)
        m.score_key_bytes += inserted.first->first.size();
}

// The cached exact score, or -1 if there is none
static double cached_score(Model &m, const std::string &x, const std::string &y, int k, int j,
                         bool directed) {
    auto found = m.chromosome_scores.find(score_key(x, y, k, j, directed));
    return found == m.chromosome_scores.end() ? -1 : found->second;
}

// Upper bound for ONE A stage when there is NO WGD (A = L_LOH o G: losses, then gains).
// Pay 1 for every NEW event (a column deeper than the one before it); ending events is free.
// X ends all events. Infinity: different lengths, X in only one string, or 0 -> positive.
// Example (gains above the line, losses below; one # = one event over that column):
//
//   column    1    2    3    4    X    6    7    8
//   source    3    3    2    1    X    1    2    2
//   target    1    2    2    3    X    2    4    3
//
//   gain +2                  #    |         #
//   gain +1                  #    |    #    #    #
//          -----------------------+---------------
//   loss -1   #    #              |
//   loss -2   #                   |
//
//   new       2    0    0    2    |    1    1    0    total 6
//
// Not exact: a running loss cannot carry over a 0 -> 0 column, so 202 -> 000 gives 4
// (the model needs 2: two losses over all three columns, the middle 0 stays 0).
// upper_bound_with_wgd() adds the WGDs (doubled) and the ancestors around this function.
static double upper_bound_no_wgd(const std::string &source, const std::string &target) {
    if (source.size() != target.size())
        return infinity;
    int pl = 0, pg = 0, total = 0;
    for (size_t i = 0; i < source.size(); ++i) {
        if (source[i] == 'X' || target[i] == 'X') {
            if (source[i] != target[i])
                return infinity;
            pl = pg = 0;
            continue;
        }
        int a = source[i] - '0', b = target[i] - '0';
        if (a == 0 && b > 0)
            return infinity;
        int loss = std::max(0, a - b), gain = std::max(0, b - a);
        total += std::max(0, loss - pl) + std::max(0, gain - pg);
        pl = loss;
        pg = gain;
    }
    return total;
}
// Apply k WGDs to a word. Capped: c -> min(2^k c, 8). Uncapped: c -> 2^k c, and the empty
// string if any 2^k c > 8 (some doubling would read a copy number above 4: no such history).
static std::string doubled(std::string word, int k, bool capped = true) {
    for (char &c : word)
        if (c != 'X') {
            int v = (c - '0') * (1 << k);
            if (!capped && v > 8)
                return std::string();
            c = '0' + std::min(8, v);
        }
    return word;
}
// upper_bound_no_wgd on a doubled word; infinity if the doubling is impossible
static double upper_bound_doubled(const std::string &source, int k, const std::string &target, bool capped) {
    auto word = doubled(source, k, capped);
    if (word.size() != source.size())
        return infinity;
    return upper_bound_no_wgd(word, target);
}
// The smallest copy number that is >= cn after k doublings: cn / 2 ^k, rounded up
// Example: cn = 5, k = 1 -> 3, (1 * 2 < 5; 2 * 2 < 5; but 3 * 2 = 6 > 5), i.e.
// Copy number 3 is the smallest copy number that reaches at least cn after k WGDs
static int smallest_before_doublings(int cn, int k) {
    int factor = 1; // 2 ^k
    for (int i = 0; i < k; ++i)
        factor *= 2;
    return (cn + factor - 1) / factor; // integer division, rounded up
}
// The upper bound WITH WGDs
// We try 9 common ancestor (11..1, 22..2, ... , 88..8 and an ancestor where every bin is smallest_before_doublings)
static double upper_bound_with_wgd(const std::string &x, const std::string &y, int k, int j, bool directed,
                                   bool capped = true) {
    if (directed)
        return upper_bound_doubled(x, j, y, capped);
    if (x.size() != y.size())
        return infinity;
    double best = infinity;
    std::string ancestor = x;
    //  11..1, 22..2, or 88..8
    for (int c = 1; c <= 8; ++c) {
        for (size_t i = 0; i < x.size(); ++i) {
            if ((x[i] == 'X') != (y[i] == 'X'))
                return infinity;
            ancestor[i] = x[i] == 'X' ? 'X' : char('0' + c);
        }
        best = std::min(best, upper_bound_doubled(ancestor, k, x, capped)
            + upper_bound_doubled(ancestor, j, y, capped));
    }
    // smallest before doublings function
    for (size_t i = 0; i < x.size(); ++i)
        if (x[i] != 'X') {
            int smallest_before_doublings_x = smallest_before_doublings(x[i] - '0', k);
            int smallest_before_doublings_y = smallest_before_doublings(y[i] - '0', j);
            ancestor[i] = char('0' + std::max(smallest_before_doublings_x, smallest_before_doublings_y));
        }
    return std::min(best, upper_bound_doubled(ancestor, k, x, capped)
        + upper_bound_doubled(ancestor, j, y, capped));
}
static double lower_bound_with_wgd(const std::string &x, const std::string &y, int branch,
                                   const BoundTables &tables) {
    // A single path through the boundary relaxation; no graph search needed
    // We are counting per breakpoint at least how many events needs to happen
    // Because there are two breakpoints per event, we need to divide by 2
    if (x.empty())
        return 0;
    int total = 0, previous = -1;
    for (size_t i = 0; i < x.size(); ++i) {
        int u = x[i] - '0', v = y[i] - '0', state = 9 * u + v;
        total += previous < 0
                    ? tables.end[branch][state]
                    : tables.edge[branch][(previous / 9 * 9 + u) * 81 + previous % 9 * 9 + v];
        previous = state;
    }
    return (total + tables.end[branch][previous] + 1) / 2;
}
// The directed model, one chromosome (no X), parent x -> child y with j WGDs: the fewest event
// boundaries at every segment boundary. out[t]: the boundary before column t; out[0] is the
// chromosome start, out[n] its end. Empty: the branch is impossible (e.g. 0 -> 1).
static std::vector<int> directed_boundaries(const std::string &x, const std::string &y, int j,
                                            const BoundTables &tables) {
    std::vector<int> out(x.size() + 1, 0);
    if (x.empty())
        return out;
    int previous = -1;
    for (size_t i = 0; i < x.size(); ++i) {
        int u = x[i] - '0', v = y[i] - '0', state = 9 * u + v;
        out[i] = previous < 0
                    ? tables.end[j][state]
                    : tables.edge[j][(previous / 9 * 9 + u) * 81 + previous % 9 * 9 + v];
        if (out[i] == 255)
            return {};
        previous = state;
    }
    out[x.size()] = tables.end[j][previous];
    return out;
}
// Every event has two boundaries: half of all boundaries, rounded up, is a lower bound of T(x, y)
static double lower_bound_directed(const std::string &x, const std::string &y, int j,
                                   const BoundTables &tables) {
    auto boundaries = directed_boundaries(x, y, j, tables);
    if (boundaries.empty())
        return infinity;
    return (std::accumulate(boundaries.begin(), boundaries.end(), 0) + 1) / 2;
}
static std::vector<int> column_masks(const Message &message) {
    // Copy number bit mask for each layer
    // for example if layer 1 accepts 1,2 the map would be 0b0000000110
    std::vector<int> masks(message.length, 0);
    // A trimmed fixed-length acceptor needs at least one state per layer.
    // With exactly that many states all arcs of a layer share a destination.
    if (message.fst.NumStates() == message.length + 1) {
        int state = message.fst.Start();
        for (auto &mask : masks) {
            for (fst::ArcIterator<Vec> it(message.fst, state); !it.Done(); it.Next()) {
                mask |= 1 << (it.Value().ilabel - 1);
                state = it.Value().nextstate;
            }
        }
        return masks;
    }
    auto ls = layers(message);
    for (int d = 0; d < message.length; ++d)
        for (int s : ls.states[d])
            for (fst::ArcIterator<Vec> it(message.fst, s); !it.Done(); it.Next())
                masks[d] |= 1 << (it.Value().ilabel - 1);
    return masks;
}
constexpr int X_BIT = 1 << 9; // bit 9: the column can be X
static double lower_bound_message(const std::vector<int> &left, const std::vector<int> &right,
                                  int branch, const BoundTables &tables) {
    // Shortest distance in the column relaxation. A layer has at most
    // 9 x 9 possible pairs. Keep just two layers instead of materializing
    // a weighted FST for each chromosome and WGD choice.
    struct Cell { int state; double cost; };
    Cell storage[2][81];
    Cell *previous = storage[0], *current = storage[1];
    const auto *edge = tables.edge[branch], *end = tables.end[branch];
    double total = 0;
    int count = 0;
    for (size_t i = 0; i <= left.size(); ++i) {
        if (i == left.size() || ((left[i] | right[i]) & X_BIT)) {
            // An ambiguous or mismatched separator gives no useful bound.
            if (i < left.size() && (left[i] != X_BIT || right[i] != X_BIT))
                return 0;
            if (count) {
                double best = infinity;
                for (int p = 0; p < count; ++p)
                    best = std::min(best, previous[p].cost + end[previous[p].state]);
                total += std::ceil(best / 2);
                count = 0;
            }
            continue;
        }
        int next = 0;
        // Most columns have just one label per child.
        for (unsigned a = left[i]; a; a &= a - 1) {
            int x = __builtin_ctz(a);
            for (unsigned b = right[i]; b; b &= b - 1) {
                int y = __builtin_ctz(b);
                int state = 9 * x + y;
                double best = count ? infinity : end[state];
                for (int p = 0; p < count; ++p) {
                    int old = previous[p].state;
                    int index = (old / 9 * 9 + x) * 81 + old % 9 * 9 + y;
                    best = std::min(best, previous[p].cost + edge[index]);
                }
                current[next++] = {state, best};
            }
        }
        if (!next) total = infinity;
        std::swap(previous, current);
        count = next;
    }
    return total;
}

// Messages are trimmed acceptors of equally good words. Any complete
// path provides a feasible upper bound. Only the exact search selects
// the parent and preserves ties.
static std::string example_word(const Vec &f) {
    std::string word;
    int state = f.Start();
    while (f.NumArcs(state)) {
        auto arc = fst::ArcIterator<Vec>(f, state).Value();
        word += symbol(arc.ilabel);
        state = arc.nextstate;
    }
    return word;
}

// The feasible history in upper_bound_with_wgd uses a constant or
// pointwise parent. Repeating an aligned column just extends the same
// intervals. Keep all columns of the messages and of the exact search.
static void shorten_example(std::string &x, std::string &y) {
    size_t n = 0;
    for (size_t i = 0; i < x.size(); ++i) {
        if (n && x[i] == x[n - 1] && y[i] == y[n - 1] && x[i] != 'X' && y[i] != 'X')
            continue;
        x[n] = x[i];
        y[n++] = y[i];
    }
    x.resize(n);
    y.resize(n);
}

// Bounds for one independent piece. The WGD cost is charged once
// for the entire genome by branch_order, never per piece.
static ChromosomeBounds piece_bounds(const Model &model, const std::vector<int> &lm,
                                     const std::vector<int> &rm, std::string x, std::string y,
                                     bool directed) {
    ChromosomeBounds bounds;
    bounds.upper.fill(infinity);
    shorten_example(x, y);
    const auto tables = bound_tables(model, directed);
    for (int k = 0; k <= (directed ? 0 : model.max_wgds); ++k)
        for (int j = 0; j <= model.max_wgds; ++j) {
            int branch = 3 * k + j;
            bounds.lower[branch] = lower_bound_message(lm, rm, branch, tables);
            bounds.upper[branch] = upper_bound_with_wgd(x, y, k, j, directed, model.capped_wgd);
        }
    return bounds;
}

static std::pair<std::vector<std::pair<double, int>>, double>
branch_order(Model &model, const std::vector<ChromosomeBounds> &chromosomes, bool directed, int *best_branch = nullptr) {
    // Set a starting best from the upper bounds.
    // Sort the 9 WGD choices so the most promising one
    // (the choice that has the lowest lower bound) comes first.
    std::vector<std::pair<double, int>> order;
    double best = infinity;
    for (int k = 0; k <= (directed ? 0 : model.max_wgds); ++k)
        for (int j = 0; j <= model.max_wgds; ++j) {
            int branch = 3 * k + j;
            double lower = k + j, upper = k + j;
            for (auto &chromosome : chromosomes) {
                lower += chromosome.lower[branch];
                upper += chromosome.upper[branch];
            }
            if (upper < best) {
                best = upper;
                if (best_branch)
                    *best_branch = branch;
            }
            order.emplace_back(lower, branch);
        }

    std::stable_sort(order.begin(), order.end(), [](const auto &a, const auto &b) {
        if (a.first != b.first)
            return a.first < b.first;
        int ac = a.second / 3 + a.second % 3, bc = b.second / 3 + b.second % 3;
        return ac == bc ? a.second < b.second : ac < bc;
    });
    return {order, best};
}