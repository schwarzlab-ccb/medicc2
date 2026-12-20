#pragma once

// B = ASASA, A = L_LOH G, S = one optional pass of segmental doublings.
// Read one bin through the actual primitive transducers, without constructing
// their Cartesian product. Each stage remembers a count of open intervals.
// The cost here is in interval boundaries: |next - previous| at a stage.
// Opening and closing a whole interval costs two boundaries. D is charged
// separately once per genome. X closes everything.
#include <array>
#include <cstdint>
#include <unordered_set>
#include "types.hpp"
#include "bounds.hpp"
#include "search.hpp"

namespace passes {
constexpr int stages = 8;  // L G S L G S L G
constexpr int unreachable = 10000;
using Key = std::array<uint64_t, 3>; // one unary bit per open event in each B
constexpr int shift[] = {0, 8, 15, 16, 24, 31, 32, 40};
constexpr int bits[] = {8, 7, 1, 8, 7, 1, 8, 7};
inline int count(uint64_t a) { return __builtin_popcountll(a); }
inline int active(const Key &key, int i) {
    return count((key[i / stages] >> shift[i % stages]) & ((1U << bits[i % stages]) - 1));
}
inline int distance(const Key &a, const Key &b) {
    return count(a[0]^b[0]) + count(a[1]^b[1]) + count(a[2]^b[2]);
}

struct Change {
    int value, depth, cost;
};
struct Options {
    Change data[9];
    int n = 0;
    const Change *begin() const { return data; }
    const Change *end() const { return data + n; }
};
struct Primitives {
    // The exported parts number their states by open count. Validate
    // this before replacing an OpenFST arc's cost by twice its weight
    // minus the change in the number of unclosed intervals.
    Options table[3][9][9];
    int doubled[9];
    // The ordinary model has exactly one L,G per block. Keep its two
    // counters in the first two fields of each block's normal key.
    bool segmental;
    Primitives(const Vec &loss, const Vec &gain, const Vec &segment, const Vec &wgd, bool x2 = true)
        : segmental(x2) {
        const Vec *parts[] = {&loss, &gain, &segment};
        for (int p = 0; p < 3; ++p) {
            const Vec &f = *parts[p];
            if (f.Start() != 0 || f.NumStates() != 1 + bits[p])
                throw std::runtime_error("Invalid ASASA primitive");
            for (int old = 0; old < f.NumStates(); ++old) {
                if (f.Final(old) != W::One()) throw std::runtime_error("Invalid final weight");
                for (fst::ArcIterator<Vec> it(f, old); !it.Done(); it.Next()) {
                    auto &a = it.Value();
                    if (a.ilabel == 10) continue;
                    if (a.ilabel < 1 || a.ilabel > 9 || a.olabel < 1 || a.olabel > 9 ||
                        a.nextstate < 0 || a.nextstate >= f.NumStates())
                        throw std::runtime_error("Invalid ASASA transition");
                    auto &t = table[p][old][a.ilabel - 1];
                    if (t.n == 9 || a.weight.Value() != std::max(0, a.nextstate - old))
                        throw std::runtime_error("Invalid interval cost in ASASA primitive");
                    t.data[t.n++] = {a.olabel - 1, a.nextstate, std::abs(a.nextstate - old)};
                }
            }
        }
        std::fill_n(doubled, 9, -1);
        for (fst::ArcIterator<Vec> it(wgd, wgd.Start()); !it.Done(); it.Next())
            if (it.Value().ilabel != 10)
                doubled[it.Value().ilabel - 1] = it.Value().olabel - 1;
    }
};

// For one predecessor, minimize the remaining boundary cost of THIS bin
// backwards through the chain. Enumerate only paths inside the budget.
// At the chromosome end include the cost of closing all surviving events.
struct Bin {
    const Options *rows[24];
    int tail[25][9];
    // A block is either two or eight stages. Avoid integer division in
    // the inner walk over all candidate interval assignments.
    int n, block_shift, block_mask;
    int block(int h) const { return h >> block_shift; }
    int phase(int h) const { return h & block_mask; }
    bool last;
    const Primitives *p;
    int output(int h, int v) const {
        return phase(h) == block_mask && h + 1 < n ? p->doubled[v] : v;
    }
    void prepare(const Primitives &parts, const Key &prev, int j, int y, bool end) {
        p = &parts;
        last = end;
        block_shift = p->segmental ? 3 : 1;
        block_mask = (1 << block_shift) - 1;
        n = (j + 1) << block_shift;
        std::fill_n(tail[n], 9, unreachable);
        tail[n][y] = 0;
        for (int h = n - 1; h >= 0; --h) {
            rows[h] = p->table[phase(h) % 3][active(prev, block(h) * stages + phase(h))];
            for (int x = 0; x < 9; ++x) {
                int best = unreachable;
                for (auto &a : rows[h][x]) {
                    int v = output(h, a.value);
                    if (v >= 0)
                        best = std::min(best, tail[h+1][v] + a.cost + (last ? a.depth : 0));
                }
                tail[h][x] = best;
            }
        }
    }
    template<class Emit>
    bool walk(int h, int x, int budget, Key &path, Emit &emit) const {
        if (h == n) return budget == 0 && emit(path);
        for (auto &a : rows[h][x]) {
            int v = output(h, a.value);
            int left = budget - a.cost - (last ? a.depth : 0);
            if (v < 0 || left < tail[h+1][v]) continue;
            uint64_t mask = ((uint64_t(1) << a.depth) - 1) << shift[phase(h)];
            path[block(h)] |= mask;
            bool stop = walk(h+1, v, left, path, emit);
            path[block(h)] ^= mask;
            if (stop) return true;
        }
        return false;
    }
    template<class Emit>
    bool each(int x, int budget, Emit emit) const {
        Key path{};
        return walk(0, x, budget, path, emit);
    }
};

struct Path {
    Key key;
    int cost, parent;
};
using Layer = std::vector<Path>;
struct KeyHash {
    size_t operator()(const Key &k) const {
        uint64_t v = (k[0] * 741103597ULL + k[1]) * 19234301ULL + k[2];
        return v ^ (v >> 33);
    }
};

// All costs on entry/return in events, excluding the WGD charge.
// Positive width finds feasible upper bounds only. Width zero proves a
// score or infeasibility within limit. A work stop (-1) proves neither.
inline int directed_run(const Primitives &parts, const std::string &x, const std::string &y,
                        int j, int limit, const std::vector<int> &suffix, int width,
                        std::vector<Key> *trace, long long *work = nullptr) {
    Layer nodes{{{}, 0, -1}}, next;
    std::unordered_set<Key, KeyHash> seen;
    std::vector<Layer> steps;
    std::vector<Bin> bins;
    for (int i = 0; i < int(x.size()); ++i) {
        bool last = i + 1 == int(x.size());
        int source = x[i] - '0', target = y[i] - '0';
        int upper = 2 * limit - (last ? 0 : suffix[i+1]);
        int lower = INF;
        if (work && (*work -= int(nodes.size()) * (j+1)) < 0) return -1;
        bins.resize(nodes.size());
        for (size_t r = 0; r < nodes.size(); ++r) {
            bins[r].prepare(parts, nodes[r].key, j, target, last);
            if (bins[r].tail[0][source] < unreachable)
                lower = std::min(lower, nodes[r].cost + bins[r].tail[0][source]);
        }
        if (lower > upper) return INF;
        if (width) upper = std::min(upper, lower + 2);
        next.clear();
        seen.clear();
        // Costs arrive in increasing order. The final bin needs one optimum only.
        bool done = false;
        for (int d = lower; d <= upper && !done; ++d) {
            const size_t cheaper = next.size();
            for (size_t r = 0; r < nodes.size() && nodes[r].cost <= d; ++r) {
                const auto &bin = bins[r];
                int delta = d - nodes[r].cost;
                if (bin.tail[0][source] >= unreachable || delta < bin.tail[0][source]) continue;
                // The unchanged key dominates all edits when it emits this bin.
                if (delta && !bin.tail[0][source]) continue;
                // Even if every boundary closes an interval, the new depth
                // is at least delta minus the old depth. It must close by X.
                if (!last && d > limit + (nodes[r].cost + distance(nodes[r].key, {})) / 2) continue;
                done = bin.each(source, delta, [&](const Key &key) {
                    if (work && (*work -= 1 + int(next.size() / 16)) < 0) return true;
                    if (!last) {
                        if (d + distance(key, {}) > 2 * limit) return false;
                        // At equal cost only identical keys dominate. Large layers
                        // often have tens of thousands of keys at the same cost.
                        const bool hashed = next.size() >= 32;
                        if (hashed) {
                            if (seen.empty())
                                for (const auto &node : next) seen.insert(node.key);
                            if (seen.count(key)) return false;
                        }
                        // A cheaper state can imitate the remaining counts by
                        // paying the key distance. Across a zero it can defer
                        // each change until the next nonzero bin.
                        size_t n = hashed ? cheaper : next.size();
                        for (size_t h = 0; h < n; ++h)
                            if (next[h].cost + distance(next[h].key, key) <= d) return false;
                        if (hashed) seen.insert(key);
                    }
                    next.push_back({key, d, int(r)});
                    return last || (width && int(next.size()) == width);
                });
                if (done) break;
            }
        }
        if (work && *work < 0) return -1;
        if (next.empty()) return INF;
        if (trace) steps.push_back(next);
        nodes.swap(next);
    }
    if (trace) {
        trace->resize(x.size());
        int at = 0;
        for (int i = int(steps.size()) - 1; i >= 0; --i) {
            (*trace)[i] = steps[i][at].key;
            at = steps[i][at].parent;
        }
    }
    return nodes.front().cost / 2;
}

// Sweep one B a stage at a time on long chromosomes. Unlike enumeration
// of complete bin histories, this also merges equivalent *partial* paths.
// The cut contains the new counts of the stages already processed and
// the previous bin's counts for the rest. No WGD or traceback is needed.
struct Partial {
    uint64_t key;
    int cn, cost, depth;
};
inline void reduce(std::vector<Partial> &states) {
    std::sort(states.begin(), states.end(), [](const Partial &a, const Partial &b) {
        if (a.cn != b.cn) return a.cn < b.cn;
        if (a.cost != b.cost) return a.cost < b.cost;
        return a.depth > b.depth;
    });
    size_t kept = 0, first = 0;
    for (auto &a : states) {
        if (kept && states[kept-1].cn != a.cn) first = kept;
        // A cheaper prefix can imitate the remaining counts by paying
        // at most one opening for each missing unary bit.
        bool dominated = false;
        for (size_t i = first; i < kept; ++i) {
            const auto &b = states[i];
            if (b.cost + count(a.key & ~b.key) <= a.cost) {
                dominated = true;
                break;
            }
        }
        if (!dominated) states[kept++] = a;
    }
    states.resize(kept);
}

inline int single_block(const Primitives &parts, const std::string &x, const std::string &y,
                        int limit, const std::vector<int> &suffix) {
    std::vector<Partial> states{{0,0,0,0}}, next;
    for (size_t i = 0; i < x.size(); ++i) {
        for (auto &a : states) a.cn = x[i] - '0';
        int target = y[i] - '0';
        for (int h = 0; h < stages; ++h) {
            uint64_t mask = ((uint64_t(1) << bits[h]) - 1) << shift[h];
            next.clear();
            for (const auto &a : states) {
                int old = count(a.key & mask);
                for (auto &t : parts.table[h % 3][old][a.cn]) {
                    if ((!t.value && target) || (h == stages-1 && t.value != target)) continue;
                    int cost = a.cost + std::max(0, t.depth - old);
                    int depth = a.depth + t.depth - old;
                    // Boundaries already paid at the cut plus a relaxation
                    // of all boundaries strictly after the current bin.
                    if (cost > limit || 2*cost - depth + suffix[i+1] > 2*limit) continue;
                    uint64_t field = ((uint64_t(1) << t.depth) - 1) << shift[h];
                    next.push_back({(a.key & ~mask) | field, t.value, cost, depth});
                }
            }
            if (next.empty()) return INF;
            reduce(next);
            states.swap(next);
        }
    }
    return states.front().cost;
}

inline double directed(const Model &m, const std::string &x, const std::string &y, int j,
                       double cap, std::vector<Key> *trace = nullptr) {
    auto suffix = directed_boundaries(x, y, j, bound_tables(m, true));
    if (suffix.empty() || cap < 0) return infinity;
    for (int i = int(x.size()) - 1; i >= 0; --i) suffix[i] += suffix[i+1];
    const int lower = (suffix[0] + 1) / 2;
    int upper = int(std::min(cap, double(INF / 4)));
    if (lower > upper) return infinity;
    // A small search provides a feasible history, never a proof of
    // optimality. Only search strictly cheaper distances afterwards.
    int candidate = directed_run(*m.passes, x, y, j, upper, suffix, 12, trace);
    upper = std::min(upper, candidate - 1);
    // A generous ceiling can fill a short beam with paths which cannot
    // afford the chromosome end. Retry at the lower bound. If a concrete
    // history fits, its score is exact. Failure still needs an exact search.
    if (x.size() >= 6 && lower <= upper) {
        int witness = directed_run(*m.passes, x, y, j, lower, suffix, 16, trace);
        if (witness != INF) return witness;
    }
    if (m.x2_gain && j == 0 && !trace && x.size() >= 8 && lower <= upper) {
        int result = single_block(*m.passes, x, y, upper, suffix);
        if (result != INF) return result;
        return candidate == INF ? infinity : candidate;
    }
    for (int budget = lower; budget <= upper; ++budget) {
        int result = directed_run(*m.passes, x, y, j, budget, suffix, 0, trace);
        if (result != INF) return result;
    }
    return candidate == INF ? infinity : candidate;
}
}  // namespace passes
