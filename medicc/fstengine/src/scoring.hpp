#pragma once

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include "types.hpp"
#include "fst_operations.hpp"
#include "astar.hpp" // make_graph
#include "search.hpp"
#include "messages.hpp"
#include "bounds.hpp"
#include "chain_search.hpp"

// Scalar scores: score() is join()/resolve() on two single profiles, keeping only the cost.
//   directed = true : T(x, y), x is the parent (one edge, j WGDs; k is not used).
//   directed = false: K(x, y) = min_z T(z, x) + T(z, y) (two edges, k and j WGDs).
// One (k, j) for the whole genome; each WGD costs 1, charged once.

// A o word (A_even o word below a doubling), cached per word (Model::suffix_cache)
static std::shared_ptr<const chain::Base> word_base(Model &m, const std::string &word, bool even) {
    std::string key = (even ? "E" : "A") + word;
    auto found = m.suffix_cache.find(key);
    if (found != m.suffix_cache.end())
        return found->second;
    auto made = chain::base(m, Message{linear(word), 0, int(word.size())}, even);
    m.suffix_cache.emplace(key, made);
    return made;
}

// The score with the WGD choice FIXED: one chromosome piece, exactly k (left) and j (right) WGDs.
// Returns the exact cost without the WGD charge, or infinity if it costs more than cap (not cached then).
// score() minimizes this over all (k, j) and adds k + j. Only score() calls it; never used by join/resolve.
//   directed = false: K(x, y)    directed = true: T(x -> y); both chain::search (chain_search.hpp)
static double fixed(Model &m, const std::string &x, const std::string &y, int k, int j, bool directed, double cap) {
    // K is symmetric: always search in the order the cache key uses.
    if (!directed && (x > y || (x == y && k > j)))
        return fixed(m, y, x, j, k, false, cap);
    const std::string key = score_key(x, y, k, j, directed);
    const auto known = m.chromosome_scores.find(key);
    if (known != m.chromosome_scores.end())
        return known->second;
    double value = directed
        ? chain::search(m, nullptr, *word_base(m, y, j > 0), 0, j, &x, cap, false, false).cost
        : chain::search(m, word_base(m, x, k > 0).get(), *word_base(m, y, j > 0), k, j, nullptr, cap, false, false).cost;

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
                double lower = directed ? 0 : lower_bound_with_wgd(a, b, branch),
                       upper = upper_bound_with_wgd(a, b, k, j, directed);
                bounds[i].lower[branch] = lower;
                bounds[i].upper[branch] = upper;
                if (lower == upper)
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
