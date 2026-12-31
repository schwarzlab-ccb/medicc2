#pragma once
// A message is the set of optimal profiles of one tree node: an acceptor whose arc and final
// weights are all zero, plus 'offset', the subtree cost that every one of those profiles shares.
// join() bottom-up: the best common ancestors of two child messages (all ties kept)
// resolve() top-down: one best child profile for a fixed parent profile

// Optimization idea 1 -- Split at chromosomes
// A and AD restart at every X, so for a FIXED WGD choice (k, j) the cost of a profile
// is the sum of its chromosome costs. Two messages can be cut after an X where BOTH have
// exactly one state: then the pieces before and after are independent. Each piece is searched
// alone; the languages are concatenated back. The WGD choice is never made per piece: one (k, j)
// for the whole genome, charged once.

#include <cmath>
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <fst/union.h>

#include "types.hpp"
#include "fst_operations.hpp"
#include "astar.hpp"
#include "search.hpp"
#include "bounds.hpp"
#include "pass_messages.hpp"
#include "scoring.hpp"



// The columns begin..end of a message as a message of its own (layers from fst_operations.hpp)
static Message slice(const Message &m, const Layers &ls, int begin, int end) {
    Message out;
    out.length = end - begin;
    std::vector<int> ids(m.fst.NumStates(), -1);
    for (int d = begin; d <= end; ++d)
        for (int s : ls.states[d])
            ids[s] = out.fst.AddState();
    out.fst.SetStart(ids[ls.states[begin].at(0)]);
    for (int d = begin; d <= end; ++d)
        for (int s : ls.states[d]) {
            if (d == end) {
                out.fst.SetFinal(ids[s], end == m.length ? m.fst.Final(s) : W::One());
                continue;
            }
            for (fst::ArcIterator<Vec> it(m.fst, s); !it.Done(); it.Next()) {
                auto a = it.Value();
                a.nextstate = ids[a.nextstate];
                out.fst.AddArc(ids[s], a);
            }
        }
    return out;
}

// Cut l and r into pairs of slices, one per chromosome. Neighbouring chromosomes whose paths
// are linked (more than one state after the X) stay in one pair.
static std::vector<std::pair<Message, Message>> split(const Message &l, const Message &r) {
    if (l.length != r.length)
        throw std::runtime_error("Length mismatch");
    auto l_layers = layers(l), r_layers = layers(r);
    std::vector<std::pair<Message, Message>> parts;
    int begin = 0;
    for (int end = 1; end <= l.length; ++end) {
        // Cut only after an X where both sides have exactly one state
        if (end != l.length &&
            !(l_layers.states[end].size() == 1 && r_layers.states[end].size() == 1 &&
              l_layers.after_x[end] && r_layers.after_x[end]))
            continue;
        parts.emplace_back(slice(l, l_layers, begin, end), slice(r, r_layers, begin, end));
        begin = end;
    }
    if (l.length == 0)
        parts.emplace_back(l, r);
    return parts;
}

// A fixed parent has a single state at every cut. Use the existing
// child acceptor for bounds and zero-edit membership tests, and copy
// a pair of slices only if a branch actually needs the exact search.
struct ParentPieces {
    const std::string &parent;
    const Message &child;
    Layers ls;
    std::vector<int> cuts{0};
    std::vector<ChromosomeBounds> bounds;
    std::vector<std::optional<std::pair<Message, Message>>> pieces;

    ParentPieces(const Model &m, const std::string &word, const Message &c)
        : parent(word), child(c), ls(layers(c)) {
        if (parent.size() != size_t(child.length))
            throw std::runtime_error("Length mismatch");
        auto example = example_word(child.fst);
        for (int i = 1; i < child.length; ++i)
            if (parent[i - 1] == 'X' && ls.after_x[i] && ls.states[i].size() == 1)
                cuts.push_back(i);
        cuts.push_back(child.length);
        pieces.resize(cuts.size() - 1);
        bounds.resize(pieces.size());
        std::vector<int> lm, rm;
        for (size_t i = 0; i < pieces.size(); ++i) {
            int begin = cuts[i], n = cuts[i + 1] - begin;
            lm.resize(n);
            rm.assign(n, 0);
            for (int d = 0; d < n; ++d) {
                lm[d] = 1 << (label(parent[begin + d]) - 1);
                for (int s : ls.states[begin + d])
                    for (fst::ArcIterator<Vec> it(child.fst, s); !it.Done(); it.Next())
                        rm[d] |= 1 << (it.Value().ilabel - 1);
            }
            bounds[i] = piece_bounds(m, lm, rm, parent.substr(begin, n), example.substr(begin, n), true);
        }
    }

    // If the example cannot be reached, check the entire language.
    // Zero copies cannot become positive, even with WGDs. Every other
    // aligned transition is feasible with single-bin losses or gains.
    // Their sum bounds the true cost, which can share edits across bins.
    double single_bin_bound() const {
        const auto &f = child.fst;
        std::vector<double> cost(f.NumStates(), infinity);
        cost[f.Start()] = 0;
        for (int d = 0; d < child.length; ++d) {
            int x = label(parent[d]);
            for (int s : ls.states[d]) {
                if (!std::isfinite(cost[s])) continue;
                for (fst::ArcIterator<Vec> it(f, s); !it.Done(); it.Next()) {
                    const auto &arc = it.Value();
                    int y = arc.ilabel;
                    if ((x == 10) != (y == 10)) throw std::runtime_error("Mixed separator column");
                    if (x == 1 && y != 1) continue; // label 1 is CN zero
                    auto &next = cost[arc.nextstate];
                    next = std::min(next, cost[s] + std::abs(x - y));
                }
            }
        }
        double best = infinity;
        for (int s : ls.states.back())
            if (f.Final(s) == W::One()) best = std::min(best, cost[s]);
        return best;
    }

    // Without local edits, the only possible output is the parent
    // doubled j times. Follow a full path so correlated choices stay linked.
    bool copy_if_accepted(size_t i, int j, bool capped, std::string &word) const {
        int begin = cuts[i], n = cuts[i + 1] - begin;
        auto candidate = doubled(parent.substr(begin, n), j, capped);
        if (candidate.size() != size_t(n)) return false;
        int s = ls.states[begin].front();
        for (char c : candidate) {
            int x = label(c);
            fst::ArcIterator<Vec> it(child.fst, s);
            while (!it.Done() && it.Value().ilabel != x) it.Next();
            if (it.Done()) return false;
            s = it.Value().nextstate;
        }
        word += candidate;
        return true;
    }

    const std::pair<Message, Message> &get(size_t i) {
        auto &piece = pieces[i];
        if (!piece) {
            int begin = cuts[i], end = cuts[i + 1];
            piece.emplace(Message{linear(parent.substr(begin, end - begin)), 0, end - begin},
                          slice(child, ls, begin, end));
        }
        return *piece;
    }
};

// Messages are trimmed, epsilon-free acceptors with unit weights. With
// no WGD or local edits both arms must spell the parent. If one child
// has just one path, membership in the other proves the unique optimum.
static bool singleton_match(const Vec &one, const Vec &other) {
    int a = one.Start(), b = other.Start();
    while (one.NumArcs(a) == 1) {
        const auto arc = fst::ArcIterator<Vec>(one, a).Value();
        fst::ArcIterator<Vec> it(other, b);
        while (!it.Done() && it.Value().ilabel != arc.ilabel) it.Next();
        if (it.Done()) return false;
        a = arc.nextstate;
        b = it.Value().nextstate;
    }
    return one.Final(a) == W::One() && other.Final(b) == W::One();
}

// Each minimal fixed-length piece has one final state with no outgoing
// arcs. Identify it with the next start. This preserves determinism and
// label order; states in different layers have different suffix lengths.
static Vec concatenate(const std::vector<Vec> &pieces) {
    Vec out;
    int seam = out.AddState();
    out.SetStart(seam);
    std::vector<int> ids;
    for (const Vec &piece : pieces) {
        ids.resize(piece.NumStates());
        for (int s = 0; s < piece.NumStates(); ++s)
            ids[s] = s == piece.Start() ? seam : out.AddState();
        for (int s = 0; s < piece.NumStates(); ++s) {
            if (piece.Final(s) == W::One()) seam = ids[s];
            for (fst::ArcIterator<Vec> it(piece, s); !it.Done(); it.Next()) {
                auto a = it.Value();
                a.nextstate = ids[a.nextstate];
                out.AddArc(ids[s], a);
            }
        }
    }
    out.SetFinal(seam, W::One());
    return out;
}

// Trimmed acceptors have fixed word length. A single path cannot branch,
// even into two arcs that immediately lead to the same next state.
static bool single_word(const Message &m) {
    if (m.fst.NumStates() != m.length + 1) return false;
    for (int s = 0; s < m.fst.NumStates(); ++s)
        if (m.fst.NumArcs(s) > 1) return false;
    return true;
}

// For fixed children, scalar chromosome scores can exclude a whole WGD
// choice before we construct any of its ancestor graphs. Keep equality:
// several choices may realize the same genome-wide optimum.
static double refine_join_bound(Model &m, const Chromosomes &words, const std::vector<int> &order,
                                std::vector<ChromosomeBounds> &bounds, int branch, double lower, double best) {
    for (int i : order) {
        // Even at equality, a loose chromosome bound can hide a losing
        // WGD choice. Prove it before building the full traceback.
        if (lower > best) break;
        auto &cost = bounds[i].lower[branch];
        if (cost == bounds[i].upper[branch]) continue;
        const auto &[x, y] = words[i];
        double other = lower - cost;
        cost = fixed(m, x, y, branch / 3, branch % 3, false, best - other);
        lower = other + cost;
    }
    return lower;
}

// Bottom-up: the language of all minimum-cost common ancestors of l and r
// Tries every WGD count pair (k, j); each WGD costs 1, charged once per genome
static Message join(Model &m, const Message &l, const Message &r) {
    auto parts = split(l, r);
    std::vector<ChromosomeBounds> bounds;
    bounds.reserve(parts.size());
    for (const auto &[left, right] : parts)
        bounds.push_back(piece_bounds(m, column_masks(left), column_masks(right),
                                      example_word(left.fst), example_word(right.fst), false));
    // Shortest chromosomes first: a short chromosome is searched faster. If the short ones
    // already use up the budget, that (k, j) is dropped without searching the long ones.
    std::vector<int> order(parts.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return parts[a].first.length < parts[b].first.length; });

    Vec combined; // union of the languages of every (k, j) that ties the best cost
    bool multiple = false;
    auto [branches, best] = branch_order(m, bounds, false);
    Chromosomes words;
    if (m.x2_gain && best >= 6 && single_word(l) && single_word(r)) {
        // Only the scalar bounds can drop shared zeros and repeated columns.
        // Preserve the original piece order for traceback. The scalar solver
        // sorts its own copy and includes the WGD charge exactly once.
        words = score_pieces(example_word(l.fst), example_word(r.fst), true);
        if (best > branches.front().first) {
            auto ranked = words;
            best = score_chromosomes(m, ranked, false, nullptr);
        }
    }
    for (auto [lower, branch]: branches) {
        if (lower > best)
            continue;
        if (!words.empty()) {
            lower = refine_join_bound(m, words, order, bounds, branch, lower, best);
            if (lower > best) continue;
        }
        int k = branch / 3, j = branch % 3;
        double total = k + j, remaining = lower - total;
        std::vector<Vec> chromosomes(parts.size());
        bool feasible = true;
        for (int i: order) {
            remaining -= bounds[i].lower[branch];
            if (total + bounds[i].lower[branch] + remaining > best) {
                feasible = false;
                break;
            }
            double room = best - total - remaining;
            if (branch == 0) {
                const auto &[left, right] = parts[i];
                if (singleton_match(left.fst, right.fst)) {
                    chromosomes[i] = left.fst;
                    continue;
                }
                if (singleton_match(right.fst, left.fst)) {
                    chromosomes[i] = right.fst;
                    continue;
                }
            }
            // Every chromosome costs >= 0, so this one may use at most best - total
            // search() keeps states equal to the cap, so ties survive
            Search result;
            if (m.passes)
                result = passes::messages(m, parts[i].first, parts[i].second, k, j, false,
                                          room, true);
            else {
                auto graph = make_graph(m, parts[i].first, parts[i].second, k, j, false);
                result = search(*graph, room, true);
            }
            if (!std::isfinite(result.cost)) {
                feasible = false;
                break;
            }
            total += result.cost;
            chromosomes[i] = canonical(std::move(result.tight), m.passes ? parts[i].first.length : -1);
        }
        if (!feasible)
            continue;
        Vec language = concatenate(chromosomes);
        if (total < best || combined.Start() < 0) {
            best = total;
            combined = std::move(language);
            multiple = false;
        } else if (total == best) {
            fst::Union(&combined, language);
            multiple = true;
        }
    }
    if (!std::isfinite(best) || combined.Start() < 0 || best + l.offset + r.offset >= INF)
        throw std::runtime_error("No finite common ancestor or cost exceeds range");
    if (multiple) combined = canonical(std::move(combined));
    return {std::move(combined), int(best) + l.offset + r.offset, l.length};
}

// Top-down: one best child word for the fixed parent word, and its cost
// (edge cost + WGDs on this edge + the child's subtree cost in child.offset).
// One answer is enough here, so only a strictly better branch replaces it; on a tie the
// smaller j (fewer WGDs) stays.
static std::pair<std::string, double> resolve(Model &m, const std::string &parent, const Message &child) {
    ParentPieces parts(m, parent, child);
    const auto &bounds = parts.bounds;
    std::string bestword;
    bool found = false;
    auto [branches, best] = branch_order(m, bounds, true);
    if (!std::isfinite(best)) {
        best = parts.single_bin_bound();
        if (!std::isfinite(best)) return {"", infinity};
    }

    for (auto [lower, branch] : branches) {
        if (lower > best || (found && lower == best))
            continue;

        double total = branch, remaining = lower - total;
        std::string word;
        word.reserve(parent.size());
        bool feasible = true;
        for (size_t i = 0; i < bounds.size(); ++i) {
            remaining -= bounds[i].lower[branch];
            if (total + bounds[i].lower[branch] + remaining > best) {
                feasible = false;
                break;
            }
            if (bounds[i].lower[branch] == 0 &&
                parts.copy_if_accepted(i, branch, m.capped_wgd, word))
                continue;
            const auto &[left, right] = parts.get(i);
            Search result;
            // The ordinary model keeps its original OpenFST tie-break
            // when multiple child profiles attain the directed score.
            if (m.x2_gain)
                result = passes::messages(m, left, right, 0, branch, true,
                                          best - total - remaining, false);
            else {
                auto graph = make_graph(m, left, right, 0, branch, true);
                result = search(*graph, best - total - remaining, true);
            }
            if (!std::isfinite(result.cost)) {
                feasible = false;
                break;
            }
            total += result.cost;
            // With ties disabled the segmental traceback has exactly one path.
            word += m.x2_gain ? example_word(result.tight) : choose(result.tight, true).first;
        }
        if (feasible && (!found || total < best)) {
            best = total;
            bestword = std::move(word);
            found = true;
        }
    }
    if (!found)
        return {"", infinity};
    return {bestword, best + child.offset};
}
