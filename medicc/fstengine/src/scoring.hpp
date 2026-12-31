#pragma once

#include <algorithm>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "types.hpp"
#include "fst_operations.hpp"
#include "astar.hpp" // make_graph
#include "pair_filter.hpp" // make_pair_graph
#include "search.hpp"
#include "passes.hpp"
#include "pass_pair.hpp"
#include "bounds.hpp"

// Scalar scores: score() is join()/resolve() on two single profiles, keeping only the cost.
//   directed = true : T(x, y), x is the parent (one edge, j WGDs; k is not used).
//   directed = false: K(x, y) = min_z T(z, x) + T(z, y) (two edges, k and j WGDs).
// One (k, j) for the whole genome; each WGD costs 1, charged once.

static double greedy_pair(const PairGraph &graph) {
    // Keep active_g unset: greedy prefixes are not necessarily shortest paths
    double cost = 0;
    for (int s = graph.exact->Start(); s >= 0;) {
        double final = graph.exact->Final(s).Value();
        if (std::isfinite(final))
            return cost + final <= graph.budget->cap ? cost + final : infinity;
        double best = infinity, weight = 0;
        int next = -1;
        for (fst::ArcIterator<Fst> it(*graph.exact, s); !it.Done(); it.Next()) {
            const auto &a = it.Value();
            double value = a.weight.Value() + (*graph.heuristic)(a.nextstate);
            if (value < best) {
                best = value;
                weight = a.weight.Value();
                next = a.nextstate;
            }
        }
        if (next < 0 || cost + best > graph.budget->cap)
            return infinity;
        cost += weight;
        s = next;
    }
    return infinity;
}

// One matrix, one model configuration. Workers retain private search
// state and local caches. Share only completed chromosome scores. Two
// workers can miss together and solve independently without blocking.
struct PairScores {
    std::mutex mutex;
    std::unordered_map<std::string, double> scores;

    double lookup(const std::string &key) {
        std::lock_guard<std::mutex> lock(mutex);
        auto it = scores.find(key);
        return it == scores.end() ? -1 : it->second;
    }
    void store(const std::string &key, double value) {
        std::lock_guard<std::mutex> lock(mutex);
        if (scores.size() >= 65536) scores.clear();
        scores.emplace(key, value);
    }
};

// The score with the WGD choice FIXED: one chromosome piece, exactly k (left) and j (right) WGDs.
// Returns the exact cost without the WGD charge, or infinity if it costs more than cap (not cached then).
// score() minimizes this over all (k, j) and adds k + j. Fixed-word joins also use it to tighten bounds.
//   directed = false: K(x, y), pair graph + A*    directed = true: T(x -> y), make_graph + Dijkstra
static double fixed(Model &m, const std::string &x, const std::string &y, int k, int j, bool directed, double cap,
                    PairScores *shared = nullptr) {
    // K is symmetric: always search in the order the cache key uses.
    if (!directed && (x > y || (x == y && k > j)))
        return fixed(m, y, x, j, k, false, cap, shared);
    const std::string key = score_key(x, y, k, j, directed);
    const auto known = m.chromosome_scores.find(key);
    if (known != m.chromosome_scores.end())
        return known->second;
    double value;
    if (m.passes && directed) {
        value = passes::directed(m, x, y, j, cap);
    } else if (m.passes) {
        // Bound shared key storage and avoid synchronization on tiny searches.
        if (shared && x.size() > 2 && x.size() <= 64 && cap >= 3) {
            value = shared->lookup(key);
            if (value < 0) {
                value = passes::pair_cost(m, x, y, k, j, cap);
                if (std::isfinite(value)) shared->store(key, value);
            }
        } else {
            value = passes::pair_cost(m, x, y, k, j, cap);
        }
    } else if (!directed) {
        // Pairs A* on the filtered pair graph (pair_filter.hpp). The filter reads the cap from graph.budget
        // which search() lowers whenever it finds a cheaper answer
        auto graph = make_pair_graph(m, x, y, k, j, cap);
        double feasible = greedy_pair(graph);
        cap = std::min(cap, feasible - 1);
        graph.budget->cap = cap;
        value = std::min(feasible,
            search(*graph.exact, cap, false, graph.heuristic.get(), graph.budget.get()).cost);
    } else {
        Message a{linear(x), 0, int(x.size())}, b{linear(y), 0, int(y.size())};
        auto graph = make_graph(m, a, b, k, j, directed);
        value = search(*graph, cap, false).cost;

    }

    if (std::isfinite(value))
        cache_score(m, key, value);
    return value;
}

using Chromosomes = std::vector<std::pair<std::string, std::string>>;

// X restarts all intervals. Aligned repeats can extend the same events.
// In a free-ancestor score, a shared zero can also be restored with
// parent zero and both arms carrying their counts.
static void append_column(Chromosomes &parts, char a, char b, bool drop_zeros) {
    if (a == 'X') {
        parts.emplace_back();
        return;
    }
    if (drop_zeros && a == '0' && b == '0') return;
    auto &[x, y] = parts.back();
    if (x.empty() || x.back() != a || y.back() != b) {
        x += a;
        y += b;
    }
}

// A low-cost projection for matrix rows. As in search_pair, the parent
// and the depth of open intervals on each arm are retained at each
// column. The last depth bucket merges all larger depths. Dropping the
// other state can only lower a path cost. When every projected path
// exceeded cap, cap + 1 remains a lower bound on the integer optimum.
static int projected_pair_lower(const Model &m, const std::string &x, const std::string &y, int k, int j, int cap) {
    constexpr int D = 3;
    auto suffix = passes::estimates<passes::DepthProjection<D, false>>(*m.passes, x, y, k, j, cap);
    int low = 2 * cap + 1;
    for (int z = 0; z <= 8; ++z)
        for (int a = 0; a < D; ++a)
            for (int b = 0; b < D; ++b) low = std::min(low, a + b + suffix.front().tail[z][a][b]);
    return (low + 1) / 2;
}

// The minimum over all WGD choices of (WGD charge + sum of the chromosome scores).
static double score_chromosomes(Model &m, Chromosomes &chromosomes, bool directed, int *wgd_count,
                                PairScores *shared = nullptr) {
    // Shortest first: cheap chromosomes use up the budget early and stop a hopeless (k, j) sooner.
    std::stable_sort(chromosomes.begin(), chromosomes.end(),
                     [](const auto &a, const auto &b) { return a.first.size() < b.first.size(); });
    // Per chromosome and WGD choice (branch = 3k + j): a lower bound and the cost of one real history
    // (upper_bound_with_wgd). Both equal: the exact score, cached without a search
    const bool scalar_pair = m.passes && !directed && !wgd_count;
    std::vector<ChromosomeBounds> bounds(chromosomes.size());
    for (size_t i = 0; i < chromosomes.size(); ++i) {
        bounds[i].upper.fill(infinity);
        auto &[a, b] = chromosomes[i];
        // Equal lengths make concatenation an unambiguous key. Preserve
        // arm order since the nine entries are indexed by (k, j).
        const bool reuse = scalar_pair && a.size() <= 64;
        if (reuse) {
            auto known = m.pair_bounds.find(a + b);
            if (known != m.pair_bounds.end()) {
                bounds[i] = known->second;
                continue;
            }
        }
        for (int k = 0; k <= (directed ? 0 : m.max_wgds); ++k)
            for (int j = 0; j <= m.max_wgds; ++j) {
                int branch = 3 * k + j;
                double known = reuse ? -1 : cached_score(m, a, b, k, j, directed);
                if (known >= 0) {
                    bounds[i].lower[branch] = bounds[i].upper[branch] = known;
                    continue;
                }
                double lower = directed ? lower_bound_directed(a, b, j, bound_tables(m, true))
                                        : lower_bound_with_wgd(a, b, branch, bound_tables(m)),
                       upper = upper_bound_with_wgd(a, b, k, j, directed, m.capped_wgd);
                // Either all plateau candidates pay a boundary, or the
                // chromosome must afford at least the cheapest plateau.
                // Independently, every open interval at any bin costs one event.
                if (m.passes && !directed && a.size() > 1 && lower != upper) {
                    const auto t = bound_tables(m);
                    int prev = -1, endpoints = 0, depth = 0, flat = INF;
                    for (size_t c = 0; c < a.size(); ++c) {
                        int cur = (a[c] - '0') * 9 + b[c] - '0';
                        int active = t.end[branch][cur];
                        depth = std::max(depth, active);
                        if (prev < 0) endpoints = active;
                        else {
                            int d = t.edge[branch][(prev / 9 * 9 + cur / 9) * 81 + prev % 9 * 9 + cur % 9];
                            int need = passes::plateau(prev, cur, branch);
                            if (!d && need) {
                                flat = std::min(flat, need);
                                ++d;
                            }
                            endpoints += d;
                        }
                        prev = cur;
                    }
                    endpoints += t.end[branch][prev];
                    lower = std::max(lower, double(std::max(depth, std::min(flat, (endpoints + 1) / 2))));
                }
                bounds[i].lower[branch] = lower;
                bounds[i].upper[branch] = upper;
                if (!reuse && lower == upper && std::isfinite(lower))
                    cache_score(m, score_key(a, b, k, j, directed), lower);
            }
        if (reuse) {
            if (m.pair_bounds.size() >= 32768) m.pair_bounds.clear();
            m.pair_bounds.emplace(a + b, bounds[i]);
        }
    }
    // Every finite initial upper bound already has a feasible WGD count.
    int best_branch = -1;
    auto [branches, best] = branch_order(m, bounds, directed, &best_branch);
    // Replace one lower bound by its exact chromosome cost. Failure to
    // improve a feasible upper bound certifies that upper bound.
    auto refine = [&](size_t i, int branch, double bound, double limit) {
        const auto &c = chromosomes[i];
        double other = bound - bounds[i].lower[branch];
        double upper = bounds[i].upper[branch];
        double room = std::min(limit - other, upper - 1);
        int k = branch / 3, j = branch % 3;
        double value = fixed(m, c.first, c.second, k, j, directed, room, shared);
        if (!std::isfinite(value) && room == upper - 1) {
            value = upper;
            cache_score(m, score_key(c.first, c.second, k, j, directed), value);
        }
        if (scalar_pair && c.first.size() <= 64 && std::isfinite(value)) {
            auto it = m.pair_bounds.find(c.first + c.second);
            if (it != m.pair_bounds.end())
                it->second.lower[branch] = it->second.upper[branch] = value;
        }
        return other + value;
    };

    // With segmental doublings a single chromosome can be expensive.
    // Reconsider the WGD choices after each refinement. Their lower
    // bounds only rise. As soon as the cheapest bound is exact, it is
    // the answer. This shortcut applies only to scalar pair distances.
    if (scalar_pair) {
        size_t next[9] = {};
        bool projected[9] = {};
        for (;;) {
            auto it = std::min_element(branches.begin(), branches.end());
            if (it == branches.end() || it->first >= best) return best;
            int branch = it->second;
            auto &i = next[branch];
            while (i < bounds.size() && bounds[i].lower[branch] == bounds[i].upper[branch]) ++i;
            if (i == bounds.size()) return it->first;
            // Before the first long chromosome of a WGD choice, try
            // strengthening all its remaining bounds in one sweep.
            // Recheck the genome-wide ranking before any exact search.
            if (shared && !projected[branch] && chromosomes[i].first.size() >= 5) {
                projected[branch] = true;
                const int k = branch / 3, j = branch % 3;
                for (size_t h = i; h < bounds.size() && it->first < best; ++h) {
                    auto &lo = bounds[h].lower[branch];
                    double hi = bounds[h].upper[branch];
                    if (lo == hi) continue;
                    const auto &[a, b] = chromosomes[h];
                    if (a.size() > 64) continue;
                    int cap = int(std::min(hi, best - it->first + lo)) - 1;
                    if (cap <= 2) continue;
                    int lb = projected_pair_lower(m, a, b, k, j, cap);
                    if (lb <= lo) continue;
                    it->first += lb - lo;
                    lo = lb;
                    auto pos = m.pair_bounds.find(a + b);
                    if (pos != m.pair_bounds.end())
                        pos->second.lower[branch] = std::max(pos->second.lower[branch], lo);
                }
                continue;
            }
            it->first = refine(i++, branch, it->first, best - 1);
            if (i == bounds.size()) best = std::min(best, it->first);
        }
    }

    for (auto [lower, branch] : branches) {
        double limit = wgd_count && branch < best_branch ? best : best - 1;
        if (!std::isfinite(lower) || lower > limit)
            continue;
        double bound = lower;
        for (size_t i = 0; i < chromosomes.size() && bound <= limit; ++i) {
            if (bounds[i].lower[branch] != bounds[i].upper[branch])
                bound = refine(i, branch, bound, limit);
        }
        if (std::isfinite(bound) && bound <= limit) {
            best = bound;
            best_branch = branch;
        }
    }
    if (wgd_count)
        *wgd_count = best_branch;
    return best;
}

static Chromosomes score_pieces(const std::string &x, const std::string &y, bool drop_zeros) {
    compatible(x, y);
    Chromosomes chromosomes(1);
    for (size_t i = 0; i < x.size(); ++i)
        append_column(chromosomes, x[i], y[i], drop_zeros);
    return chromosomes;
}

static double score(Model &m, const std::string &x, const std::string &y, bool directed, int *wgd_count = nullptr) {
    auto chromosomes = score_pieces(x, y, m.passes && !directed);
    return score_chromosomes(m, chromosomes, directed, wgd_count);
}
