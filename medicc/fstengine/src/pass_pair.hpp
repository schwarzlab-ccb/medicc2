#pragma once
#include "pass_messages.hpp"
#include <unordered_set>
#include <cstring>

namespace passes {
// Relax a branch's vector of open intervals to its total depth (with
// an overflow bucket). Keep the common parent CN at every position.
// For each pair of neighbouring bins, find the cheapest transformation
// conditional on those two depths and the input and output symbols.
// Consecutive pairs can forget which stages held the intervals. This
// gives a lower bound, never a feasible score.
struct DepthTable {
    static constexpr int D = 7, N = 9 * D;
    using Matrix = unsigned char[N][N];
    unsigned char edge[3][9][9][N][N];
    unsigned char single[3][9][9][D];

    explicit DepthTable(const Primitives &p) {
        // Relax the start rules at zero by taking any stage depth that
        // occurs on an arc with this input, regardless of its predecessor.
        std::vector<std::pair<int, int>> steps[3][9];
        for (int h = 0; h < 3; ++h)
            for (int x = 0; x < 9; ++x)
                for (int q = 0; q <= bits[h]; ++q)
                    for (auto t : p.table[h][q][x]) {
                        auto &s = steps[h][x];
                        auto item = std::make_pair(t.value, t.depth);
                        if (std::find(s.begin(), s.end(), item) == s.end()) s.push_back(item);
                    }
        std::memset(single, 255, sizeof single);
        for (int a = 0; a < 9; ++a)
            for (int b = 0; b < 9; ++b) {
                Matrix buf[2];
                std::memset(buf[0], 255, sizeof buf[0]);
                buf[0][a * D][b * D] = 0;
                for (int h = 0; h < 3 * stages; ++h) {
                    auto &cur = buf[h & 1], &next = buf[1 - (h & 1)];
                    std::memset(next, 255, sizeof next);
                    int op = h % stages % 3;
                    for (int u = 0; u < N; ++u)
                        for (int v = 0; v < N; ++v) {
                            int cost = cur[u][v];
                            if (cost == 255) continue;
                            int x = u / D, y = v / D;
                            if (h && h % stages == 0) {
                                x = p.doubled[x];
                                y = p.doubled[y];
                            }
                            if (x < 0 || y < 0) continue;
                            for (auto [r, l] : steps[op][x])
                                for (auto [s, t] : steps[op][y]) {
                                    auto &dst = next[r * D + std::min(D - 1, u % D + l)]
                                                    [s * D + std::min(D - 1, v % D + t)];
                                    dst = std::min<int>(dst, cost + std::abs(l - t));
                                }
                        }
                    if ((h + 1) % stages == 0) {
                        int j = h / stages;
                        std::memcpy(edge[j][a][b], next, sizeof next);
                        if (a == b)
                            for (int u = 0; u < N; ++u)
                                if (!next[u][u]) single[j][a][u / D][u % D] = u % D;
                    }
                }
            }
    }
};

inline const DepthTable &depth_table(const Primitives &p) {
    if (p.doubled[8] < 0) {
        static const DepthTable uncapped(p);
        return uncapped;
    }
    static const DepthTable capped(p);
    return capped;
}

constexpr int D = DepthTable::D;
struct Estimate {
    int tail[9][D][D];
    int low[9], best;
};
struct Label {
    int z, a, b, cost;
};

inline std::vector<Estimate> estimates(const Primitives &parts, const std::string &x, const std::string &y,
                                       int k, int j) {
    auto &t = depth_table(parts);
    std::vector<Estimate> suffix(x.size());
    std::vector<Label> next, here;
    for (int i = int(x.size()) - 1; i >= 0; --i) {
        auto &s = suffix[i];
        s.best = INF;
        here.clear();
        int u = x[i] - '0', v = y[i] - '0';
        for (int z = 0; z < 9; ++z) {
            s.low[z] = INF;
            for (int a = 0; a < D; ++a)
                for (int b = 0; b < D; ++b) {
                    int &best = s.tail[z][a][b];
                    best = INF;
                    if (t.single[k][z][u][a] == 255 || t.single[j][z][v][b] == 255) continue;
                    if (i + 1 == int(x.size()))
                        best = a + b;
                    else {
                        for (auto q : next) {
                            if (q.cost >= best) break;
                            int da = t.edge[k][z][q.z][u * D + a][(x[i + 1] - '0') * D + q.a];
                            int db = t.edge[j][z][q.z][v * D + b][(y[i + 1] - '0') * D + q.b];
                            best = std::min(best, q.cost + da + db);
                            if (best == a + b) break;
                        }
                    }
                    here.push_back({z, a, b, best});
                    s.low[z] = std::min(s.low[z], best);
                    s.best = std::min(s.best, best);
                }
        }
        std::sort(here.begin(), here.end(), [](auto p, auto q) { return p.cost < q.cost; });
        next.swap(here);
    }
    return suffix;
}

struct PairState {
    Key a, b;
    int cost, depth, rank;
    bool operator==(const PairState &o) const { return a == o.a && b == o.b; }
};
struct PairHash {
    size_t operator()(const PairState &p) const {
        uint64_t v = p.a[0];
        for (uint64_t w : {p.a[1], p.a[2], p.b[0], p.b[1], p.b[2]})
            v = v * 19234301ULL + w;
        return v ^ (v >> 33);
    }
};
using Frontier = std::vector<PairState>;
// Even if every change closes an active interval, an arm with depth
// h cannot get below |h-delta| after delta boundaries (and depth has
// fixed parity). Check whether any projected endpoint can still fit.
inline bool allows(const Estimate &t, int z, int da, int db, int l, int r, int room) {
    for (int a = std::abs(da - l); a <= da + l; a += 2) {
        for (int b = std::abs(db - r); b <= db + r; b += 2) {
            if (t.tail[z][std::min(D - 1, a)][std::min(D - 1, b)] <= room) return true;
            if (b >= D - 1) break;
        }
        if (a >= D - 1) break;
    }
    return false;
}

struct PairBin {
    Bin left, right;
    int best;
};
// All costs inside the search count interval boundaries. Expand the
// smaller frontier, using the opposite direction's relaxed costs at
// that position. Equal keys have the same continuation costs. A
// cheaper state also dominates any state it can match by paying for
// the differing active intervals (triangle inequality).
inline bool pair_feasible(const Primitives &parts, const std::string &x, const std::string &y, int k, int j,
                          int budget, int width, const std::vector<Estimate> &suffix,
                          const std::vector<Estimate> *prefix = nullptr) {
    Frontier f[2] = {{PairState{}}, {PairState{}}}, after;
    std::unordered_set<PairState, PairHash> seen;
    std::vector<PairBin> bins;
    int lo = 0, hi = int(x.size()) - 1;
    while (lo <= hi) {
        bool back = prefix && f[0].size() > f[1].size();
        int i = back ? hi-- : lo++;
        bool last = lo > hi;
        auto &before = f[back], &other = f[!back];
        const auto &t = back ? (*prefix)[x.size() - 1 - i] : suffix[i];
        int upper = 2 * budget - std::max(t.best, other.front().cost);
        if (upper < before.front().cost) return false;
        int lower = INF;
        bins.resize(before.size());
        for (size_t r = 0; r < before.size(); ++r) {
            auto &q = before[r];
            auto &bin = bins[r];
            bool close = last && !prefix;
            bin.left.prepare(parts, q.a, k, x[i] - '0', close);
            bin.right.prepare(parts, q.b, j, y[i] - '0', close);
            bin.best = unreachable;
            for (int z = 0; z < 9; ++z)
                bin.best = std::min(bin.best, bin.left.tail[0][z] + bin.right.tail[0][z]);
            if (close && q.cost + bin.best <= 2 * budget) return true;
            lower = std::min(lower, q.cost + bin.best);
        }
        if (last && !prefix) return false;
        after.clear();
        seen.clear();
        if (width) upper = std::min(upper, lower + 2);
        for (int d = lower; d <= upper; ++d) {
            size_t cheaper = after.size();
            for (size_t r = 0; r < before.size() && before[r].cost <= d; ++r) {
                auto &q = before[r];
                int delta = d - q.cost;
                auto &bin = bins[r];
                if (bin.best > delta || (!bin.best && delta)) continue;
                if (d > budget + (q.cost + q.depth) / 2) continue;
                for (int z = 0; z <= 8; ++z)
                    if (d + t.low[z] <= 2 * budget)
                        for (int a = bin.left.tail[0][z]; a <= delta - bin.right.tail[0][z]; ++a) {
                            int left_depth = distance(q.a, {});
                            if (delta >= 2 &&
                                !allows(t, z, left_depth, q.depth - left_depth, a, delta - a, 2 * budget - d))
                                continue;
                            bool stop = bin.left.each(z, a, [&](const Key &lhs) {
                                return bin.right.each(z, delta - a, [&](const Key &rhs) {
                                    int da = distance(lhs, {}), db = distance(rhs, {});
                                    int estimate = std::max(
                                        da + db, t.tail[z][std::min(D - 1, da)][std::min(D - 1, db)]);
                                    if (d + estimate > 2 * budget) return false;
                                    PairState cand{lhs, rhs, d, da + db, d + estimate};
                                    if (!seen.insert(cand).second) return false;
                                    if (last) {
                                        for (const auto &v : other) {
                                            if (v.cost + d > 2 * budget) break;
                                            if (v.cost + d + distance(lhs, v.a) + distance(rhs, v.b) <=
                                                2 * budget)
                                                return true;
                                        }
                                        return false;
                                    }
                                    for (size_t h = 0; h < cheaper; ++h) {
                                        const auto &v = after[h];
                                        if (v.cost + distance(v.a, lhs) + distance(v.b, rhs) <= d)
                                            return false;
                                    }
                                    // Check the next column with these exact active intervals
                                    // before letting this state enlarge the next frontier.
                                    if (!width && d + t.best + 5 >= 2 * budget) {
                                        int next = back ? hi : lo;
                                        const auto &nt = back ? (*prefix)[x.size() - 1 - next] : suffix[next];
                                        Bin l, r;
                                        l.prepare(parts, lhs, k, x[next] - '0', false);
                                        r.prepare(parts, rhs, j, y[next] - '0', false);
                                        bool possible = false;
                                        for (int c = 0; c <= 8 && !possible; ++c) {
                                            int max_delta = 2 * budget - d - nt.low[c];
                                            for (int a = l.tail[0][c];
                                                 a <= max_delta - r.tail[0][c] && !possible; ++a)
                                                for (int b = r.tail[0][c]; b <= max_delta - a; ++b)
                                                    if (allows(nt, c, da, db, a, b, 2 * budget - d - a - b)) {
                                                        possible = true;
                                                        break;
                                                    }
                                        }
                                        if (!possible) return false;
                                    }
                                    after.push_back(cand);
                                    return width && int(after.size()) >= width * 6;
                                });
                            });
                            if (stop) {
                                if (last) return true;
                                goto advance;
                            }
                        }
            }
        }
    advance:
        if (after.empty()) return false;
        if (width && int(after.size()) > width) {
            // Keep several distinct interval configurations per pattern,
            // so ties between copies of an idle stage do not fill the beam.
            std::stable_sort(after.begin(), after.end(), [](auto &a, auto &b) {
                return std::pair(a.rank, a.depth) < std::pair(b.rank, b.depth);
            });
            std::unordered_map<unsigned long long, int> diversity;
            auto shape = [](const Key &key) {
                unsigned long long id = 0;
                for (auto v : key)
                    id = (id << 10) + 64 * count(v & 0x00ff00ff00ffULL) + 4 * count(v & 0x7f007f007f00ULL) +
                         count(v & 0x000080008000ULL);
                return id;
            };
            size_t keep = 0;
            for (const auto &v : after) {
                if (++diversity[(shape(v.a) << 30) | shape(v.b)] > 4) continue;
                after[keep++] = v;
                if (int(keep) == width) break;
            }
            after.resize(keep);
            std::sort(after.begin(), after.end(), [](auto &a, auto &b) { return a.cost < b.cost; });
        }
        before.swap(after);
    }
    return false;
}

// A finite beam can supply a feasible witness at this budget. Only
// the unrestricted search may reject a budget. A reverse traversal
// charges the same boundaries: changes across zero runs are moved to
// the next informative bin. When two frontiers meet, the Hamming
// distance of their unary keys charges the outstanding boundaries.
inline double pair_cost(const Model &m, const std::string &x, const std::string &y, int k, int j,
                        double cap) {
    if (cap < 0 || x.empty()) return cap < 0 ? infinity : 0.;
    if (cap <= 2 || x.size() <= 2)
        return messages(m, {linear(x), 0, int(x.size())}, {linear(y), 0, int(y.size())}, k, j, false, cap,
                        false, false)
            .cost;
    auto suffix = estimates(*m.passes, x, y, k, j);
    int low = INF;
    for (int z = 0; z <= 8; ++z)
        for (int a = 0; a < D; ++a)
            for (int b = 0; b < D; ++b)
                low = std::min(low, a + b + suffix.front().tail[z][a][b]);
    std::vector<Estimate> rev;
    auto px = std::string(x.rbegin(), x.rend()), py = std::string(y.rbegin(), y.rend());
    for (int budget = (low + 1) / 2; budget <= cap; ++budget) {
        if (budget >= 4) {
            if (pair_feasible(*m.passes, x, y, k, j, budget, 16, suffix)) return budget;
            if (rev.empty()) rev = estimates(*m.passes, px, py, k, j);
            if (pair_feasible(*m.passes, px, py, k, j, budget, 40, rev)) return budget;
            if (pair_feasible(*m.passes, x, y, k, j, budget, 96, suffix)) return budget;
            if (pair_feasible(*m.passes, px, py, k, j, budget, 160, rev)) return budget;
        }
        if (pair_feasible(*m.passes, x, y, k, j, budget, 0, suffix, rev.empty() ? nullptr : &rev))
            return budget;
    }
    return infinity;
}
} // namespace passes
