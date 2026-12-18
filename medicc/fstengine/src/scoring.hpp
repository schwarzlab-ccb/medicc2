#pragma once

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include "types.hpp"
#include "fst_operations.hpp"
#include "astar.hpp" // make_graph
#include "pair_filter.hpp" // make_pair_graph
#include "search.hpp"
#include "messages.hpp"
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

// The score with the WGD choice FIXED: one chromosome piece, exactly k (left) and j (right) WGDs.
// Returns the exact cost without the WGD charge, or infinity if it costs more than cap (not cached then).
// score() minimizes this over all (k, j) and adds k + j. Only score() calls it; never used by join/resolve.
//   directed = false: K(x, y), pair graph + A*    directed = true: T(x -> y), make_graph + Dijkstra
static double fixed(Model &m, const std::string &x, const std::string &y, int k, int j, bool directed, double cap) {
    // K is symmetric: always search in the order the cache key uses.
    if (!directed && (x > y || (x == y && k > j)))
        return fixed(m, y, x, j, k, false, cap);
    const std::string key = score_key(x, y, k, j, directed);
    const auto known = m.chromosome_scores.find(key);
    if (known != m.chromosome_scores.end())
        return known->second;
    double value;
    if (m.x2_gain && directed) {
        value = passes::directed(m, x, y, j, cap);
    } else if (m.x2_gain) {
        value = passes::pair_cost(m, x, y, k, j, cap);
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

// The minimum over all WGD choices of (WGD charge + sum of the chromosome scores).
static double score(Model &m, const std::string &x, const std::string &y, bool directed, int *wgd_count=nullptr) {
    compatible(x, y);
    // One entry per chromosome: [(chr_1_x, chr_1_y), (chr_2_x, chr_2_y), ...] (the X is dropped:
    // A and AD restart there). Inside a chromosome, a column equal to the previous one in BOTH
    // strings is dropped too: the events that change the previous column can cover it at no
    // extra cost.
    std::vector<std::pair<std::string, std::string>> chromosomes(1);
    for (size_t i = 0; i < x.size(); ++i) {
        if (x[i] == 'X') {
            chromosomes.emplace_back();
            continue;
        }
        // In the free-ancestor distance an aligned zero can always be
        // restored with parent zero and both arms carrying their counts.
        // Deleting that bin cannot increase boundary variation either.
        if (m.x2_gain && !directed && x[i] == '0' && y[i] == '0') continue;
        auto &s = chromosomes.back();
        if (s.first.empty() || s.first.back() != x[i] || s.second.back() != y[i]) {
            s.first += x[i];
            s.second += y[i];
        }
    }
    // Shortest first: cheap chromosomes use up the budget early and stop a hopeless (k, j) sooner.
    std::stable_sort(chromosomes.begin(), chromosomes.end(),
                     [](const auto &a, const auto &b) { return a.first.size() < b.first.size(); });
    // Per chromosome and WGD choice (branch = 3k + j): a lower bound and the cost of one real history
    // (upper_bound_with_wgd). Both equal: the exact score, cached without a search
    std::vector<ChromosomeBounds> bounds(chromosomes.size());
    for (size_t i = 0; i < chromosomes.size(); ++i) {
        bounds[i].upper.fill(infinity);
        auto &[a, b] = chromosomes[i];
        for (int k = 0; k <= (directed ? 0 : m.max_wgds); ++k)
            for (int j = 0; j <= m.max_wgds; ++j) {
                int branch = 3 * k + j;
                double known = cached_score(m, a, b, k, j, directed);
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
                if (m.x2_gain && !directed && a.size() > 1 && lower != upper) {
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
                if (lower == upper && std::isfinite(lower))
                    cache_score(m, score_key(a, b, k, j, directed), lower);
            }
    }
    // Every finite initial upper bound already has a feasible WGD count.
    int best_branch = -1;
    auto [branches, best] = branch_order(m, bounds, directed, &best_branch);
    for (auto [lower, branch] : branches) {
        double limit = wgd_count && branch < best_branch ? best : best - 1;
        if (!std::isfinite(lower) || lower > limit)
            continue;
        // bound: a lower bound of this branch that becomes exact chromosome by chromosome
        //   bound = k + j + exact(pieces searched so far) + lower(pieces not searched yet)
        double bound = lower;
        int k = branch / 3, j = branch % 3;
        for (size_t i = 0; i < chromosomes.size(); ++i) {
            if (bound > limit)
                break;
            double before = bounds[i].lower[branch], other = bound - before;
            if (before == bounds[i].upper[branch]) continue;
            double room = std::min(limit - other, bounds[i].upper[branch] - 1);
            double value = fixed(m, chromosomes[i].first, chromosomes[i].second, k, j, directed, room);
            if (!std::isfinite(value) && room == bounds[i].upper[branch] - 1) {
                value = bounds[i].upper[branch];
                cache_score(m, score_key(chromosomes[i].first, chromosomes[i].second, k, j, directed), value);
            }
            if (!std::isfinite(value)) {
                bound = infinity;
                break;
            }
            bound += value - before; // this piece: swap its lower bound for its exact value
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
