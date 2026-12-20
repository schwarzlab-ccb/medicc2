#pragma once
#include "pass_messages.hpp"
#include <unordered_set>
#include <type_traits>
#include "pass_diagram.hpp"

namespace passes {
struct Label {
    int z, a, b, cost;
};

// Dense projected labels make the direct loop over all label pairs expensive.
// At a given bin each child symbol is fixed. Each next label thus has
// exactly one right-to-left edge row per parent and arm. Use the transpose
// symmetry of the edge tables to access that row contiguously.
template <class Table> struct DenseRelaxation {
    static constexpr int N = Table::D;
    static constexpr int pad = (N + 15) / 16 * 16;
    static constexpr int none = 10000;
    using Costs = uint16_t[pad];
    Costs rows[N];
    // Pull a pair of neighbouring children through one relaxed transition.
    // For given current parent z group the remote labels by (parent, left).
    // First minimize over the remote right arm, then over the remote left.
    void compute(const Table &t, const std::vector<Label> &next,
                int k, int j, int z, int u, int v) {
        struct Group { int parent, left; };
        int idx[9][N] = {};
        Costs temp[9 * N];
        Group group[9 * N];
        int n = 0;
        for (const auto &q : next) {
            int &g = idx[q.z][q.a % N];
            if (!g) {
                group[n] = {q.z, q.a};
                std::fill_n(temp[n], N, none);
                g = ++n;
            }
            auto &dst = temp[g - 1];
            auto src = t.edge[j][q.z][z][q.b] + v * N;
            for (int b = 0; b < N; ++b)
                dst[b] = std::min<uint16_t>(dst[b], q.cost + src[b]);
        }
        for (int a = 0; a < N; ++a) {
            auto &row = rows[a];
            std::fill_n(row, N, none);
            if (t.single[k][z][u][a] == 255) continue;
            for (int g = 0; g < n; ++g) {
                int add = t.edge[k][z][group[g].parent][u * N + a][group[g].left];
                for (int b = 0; b < N; ++b)
                    row[b] = std::min<uint16_t>(row[b], temp[g][b] + add);
            }
        }
    }
};

template <class Table>
inline std::vector<Estimate<Table>> estimates(const Primitives &parts, const std::string &x,
                                              const std::string &y, int k, int j, double cap) {
    auto &t = depth_table<Table>(parts);
    constexpr int D = Table::levels, N = Table::D;
    std::vector<Estimate<Table>> suffix(x.size());
    std::vector<Label> next, here;
    std::unique_ptr<DenseRelaxation<Table>> dense;
    for (int i = int(x.size()) - 1; i >= 0; --i) {
        auto &s = suffix[i];
        s.best = INF;
        here.clear();
        int u = x[i] - '0', v = y[i] - '0';
        for (int z = 0; z < 9; ++z) {
            // The 255 sentinel exceeds twice the cap here. All finite
            // sums fit in uint16_t, with room for two edge costs.
            bool use_dense = false;
            if constexpr (Table::marked) {
                // Both the plateau and loss projections can have dense
                // layers. On small layers the direct scan is cheaper.
                constexpr size_t threshold = std::is_same_v<Table, LossTable> ? 128 : 90;
                use_dense = next.size() > threshold && cap <= 60;
                if (use_dense) {
                    if (!dense) dense = std::make_unique<DenseRelaxation<Table>>();
                    dense->compute(t, next, k, j, z, u, v);
                }
            }
            s.low[z] = INF;
            for (auto &row : s.tail[z]) std::fill_n(row, D, INF);
            if constexpr (Table::marked)
                for (auto &row : s.marked[z]) std::fill_n(row, N, INF);
            for (int a = 0; a < N; ++a) {
                if (t.single[k][z][u][a] == 255) continue;
                for (int b = 0; b < N; ++b) {
                    int depth = a % D + b % D;
                    if (depth > cap || t.single[j][z][v][b] == 255) continue;
                    int best = INF;
                    if (i + 1 == int(x.size()))
                        best = depth;
                    else if (use_dense)
                        best = dense->rows[a][b];
                    else
                        for (const auto &q : next) {
                            if (q.cost >= best) break;
                            int da = t.edge[k][z][q.z][u * N + a][q.a];
                            int db = t.edge[j][z][q.z][v * N + b][q.b];
                            best = std::min(best, q.cost + da + db);
                            if (best == depth) break;
                        }
                    // At least depth openings precede this cut. Omit a
                    // label only if no budget in this call can reach it.
                    if (best == INF || best + depth > 2 * cap) continue;
                    if constexpr (Table::marked) s.marked[z][a][b] = best;
                    auto &relaxed = s.tail[z][a % D][b % D];
                    relaxed = std::min(relaxed, best);
                    here.push_back({z, u * N + a, v * N + b, best});
                    s.low[z] = std::min(s.low[z], best);
                }
            }
            s.best = std::min(s.best, s.low[z]);
        }
        std::sort(here.begin(), here.end(), [](auto p, auto q) { return p.cost < q.cost; });
        next.swap(here);
    }
    return suffix;
}

// A positive chromosome never passes through zero. Cancel simultaneous
// L and G in an A by taking the positive/negative parts of G - L.
// The total boundary variation of that difference cannot increase.
inline bool canonical_gains(const Key &key) {
    constexpr uint64_t first = 0x000100010001ULL;
    for (auto w : key)
        if (w & (w >> 8) & first) return false;
    return true;
}
struct PairState {
    Key a, b;
    int cost, depth, rank;
    bool operator==(const PairState &o) const { return a == o.a && b == o.b; }
};
struct PairHash {
    size_t operator()(const PairState &p) const {
        uint64_t v = p.a[0];
        for (uint64_t w : {p.a[1], p.a[2], p.b[0], p.b[1], p.b[2]}) v = v * 19234301ULL + w;
        return v ^ (v >> 33);
    }
};
using Frontier = std::vector<PairState>;
// Given a candidate q, ask whether some indexed state v can reach it
// within a boundary budget: cost(v) + Hamming(v,q) <= limit.
// Group v by openings = (cost + depth)/2. In one group this is exactly
// |v & q| >= openings + ceil((depth(q) - limit)/2). Store the transposed
// unary keys so a single word counts matches for 64 states at once.
class FrontierIndex {
    static constexpr int positions = 2 * 3 * 48;
    struct Group {
        int openings;
        size_t begin, end;
    };
    std::vector<Group> groups;
    std::vector<uint64_t> masks;
    size_t stride = 0;

    template <class Visit> static void visit_bits(const PairState &q, Visit visit) {
        int base = 0;
        for (auto word : {q.a[0], q.a[1], q.a[2], q.b[0], q.b[1], q.b[2]}) {
            while (word) {
                visit(base + __builtin_ctzll(word));
                word &= word - 1;
            }
            base += 48;
        }
    }

  public:
    void build(const Frontier &states, size_t n) {
        groups.clear();
        stride = 0;
        if (n < 96) return;
        std::vector<std::pair<int, size_t>> order;
        order.reserve(n);
        for (size_t i = 0; i < n; ++i) order.emplace_back((states[i].cost + states[i].depth) / 2, i);
        std::sort(order.begin(), order.end());
        for (size_t i = 0; i < n;) {
            size_t end = i + 1;
            while (end < n && order[end].first == order[i].first) ++end;
            size_t start = stride;
            stride += (end - i + 63) / 64;
            groups.push_back({order[i].first, start, stride});
            i = end;
        }
        masks.assign(positions * stride, 0);
        size_t start = 0, group = 0;
        for (size_t i = 0; i < n; ++i) {
            if (order[i].first != groups[group].openings) {
                ++group;
                start = i;
            }
            size_t word = groups[group].begin + (i - start) / 64;
            uint64_t bit = uint64_t(1) << ((i - start) % 64);
            visit_bits(states[order[i].second], [&](int p) { masks[p * stride + word] |= bit; });
        }
    }

    bool fits(const PairState &q, int limit, const Frontier &states, size_t n) const {
        // Four counter bits suffice for queries with at most 15 active
        // intervals. For deeper queries and small layers use the exact scan.
        if (!stride || q.depth > 15) {
            for (size_t i = 0; i < n && states[i].cost <= limit; ++i) {
                const auto &v = states[i];
                if (v.cost + distance(q.a, v.a) + distance(q.b, v.b) <= limit) return true;
            }
            return false;
        }
        const uint64_t *columns[15];
        int count = 0;
        visit_bits(q, [&](int p) { columns[count++] = masks.data() + p * stride; });
        for (const auto &g : groups) {
            int required = g.openings + (q.depth - limit) / 2 + ((q.depth - limit) % 2 > 0);
            if (required <= 0) return true;
            if (required > count) break;
            for (size_t j = g.begin; j < g.end; ++j) {
                uint64_t ones = 0, twos = 0, fours = 0, eights = 0;
                for (int i = 0; i < count; ++i) {
                    uint64_t add = columns[i][j], carry = add & ones;
                    ones ^= add;
                    uint64_t next = carry & twos;
                    twos ^= carry;
                    eights |= next & fours;
                    fours ^= next;
                }
                // Compare against the threshold from low bit to high.
                uint64_t ok = (required & 1) ? ones : ~uint64_t(0);
                ok = (required & 2) ? ok & twos : ok | twos;
                ok = (required & 4) ? ok & fours : ok | fours;
                ok = (required & 8) ? ok & eights : ok | eights;
                if (ok) return true;
            }
        }
        return false;
    }
};

// Even if every change closes an active interval, an arm with depth
// h cannot get below |h-delta| after delta boundaries (and depth has
// fixed parity). Check whether any projected endpoint can still fit.
template <class Table>
inline bool allows(const Estimate<Table> &t, int z, int da, int db, int l, int r, int room) {
    constexpr int D = Table::levels;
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

enum class Witness { Full, FinalUnits, LocalDoublings };
// Restricting the optional witness search to fewer stages can find
// solutions that would otherwise be crowded out by equivalent choices.
// These masks keep the last L,G in each B and optionally the two S passes.
inline bool witness_stages(const Key &key, Witness mode) {
    if (mode == Witness::Full) return true;
    uint64_t discard = mode == Witness::FinalUnits ? 0xffffffffULL : 0x7fff7fffULL;
    return !((key[0] | key[1] | key[2]) & discard);
}

// All costs inside the search count interval boundaries. Expand the
// smaller frontier, using the opposite direction's relaxed costs at
// that position. Equal keys have the same continuation costs. A
// cheaper state also dominates any state it can match by paying for
// the differing active intervals (triangle inequality).
template <class Table>
inline bool pair_feasible(const Primitives &parts, const std::string &x, const std::string &y, int k, int j,
                          int budget, int width, const std::vector<Estimate<Table>> &suffix,
                          const std::vector<Estimate<Table>> *prefix = nullptr,
                          Witness mode = Witness::Full) {
    constexpr int D = Table::levels;
    bool positive_x = x.find('0') == std::string::npos, positive_y = y.find('0') == std::string::npos;
    Frontier f[2] = {{PairState{}}, {PairState{}}}, after;
    std::unordered_set<PairState, PairHash> seen;
    std::vector<PairBin> bins;
    // A witness is optional. Its width alone does not bound the number
    // of rejected interval combinations examined while filling it.
    int trials = 50000;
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
        if (width && mode == Witness::Full) upper = std::min(upper, lower + 2);
        FrontierIndex opposite, cheaper_index;
        if (!width && prefix) opposite.build(other, other.size());
        for (int d = lower; d <= upper; ++d) {
            size_t cheaper = after.size();
            if (!width) cheaper_index.build(after, cheaper);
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
                                if (width && --trials <= 0) return true;
                                if (!witness_stages(lhs, mode)) return false;
                                // Low bits of the first L and G count fields
                                // indicate any initial loss or gain. With a
                                // free ancestor, a positive arm never needs a
                                // first gain. If only one arm is positive we
                                // can make its entire first A the identity.
                                // See tools/segmental_passes.md for the TV proof.
                                if (positive_x && (!canonical_gains(lhs) || (lhs[0] & 256) ||
                                                   (!positive_y && (lhs[0] & 1))))
                                    return false;
                                return bin.right.each(z, delta - a, [&](const Key &rhs) {
                                    if (width && --trials <= 0) return true;
                                    if (!witness_stages(rhs, mode)) return false;
                                    if (positive_y && (!canonical_gains(rhs) || (rhs[0] & 256) ||
                                                       (!positive_x && (rhs[0] & 1))))
                                        return false;
                                    // Lower the free ancestor instead of
                                    // paying for initial losses on both arms.
                                    if (lhs[0] & rhs[0] & 1) return false;
                                    int da = distance(lhs, {}), db = distance(rhs, {});
                                    int estimate = std::max(
                                        da + db, t.tail[z][std::min(D - 1, da)][std::min(D - 1, db)]);
                                    if (d + estimate > 2 * budget) return false;
                                    if constexpr (Table::marked) {
                                        int sa = marked_depth<Table>(parts, lhs, k, z),
                                            sb = marked_depth<Table>(parts, rhs, j, z);
                                        estimate = std::max(estimate, t.marked[z][sa][sb]);
                                        if (d + estimate > 2 * budget) return false;
                                    }
                                    PairState cand{lhs, rhs, d, da + db, d + estimate};
                                    if (!seen.insert(cand).second) return false;
                                    // The unprocessed gap costs at least the Hamming distance
                                    // to a surviving opposite key. At the meeting cut this
                                    // condition is sufficient as well. A cheap first key
                                    // can certify it by the triangle inequality through zero.
                                    int through_zero = d + cand.depth + other.front().cost + other.front().depth;
                                    if (prefix && (last || through_zero > 2 * budget)) {
                                        if (!opposite.fits(cand, 2 * budget - d, other, other.size()))
                                            return false;
                                        if (last) return true;
                                    }
                                    if (cheaper_index.fits(cand, d, after, cheaper)) return false;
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
                                if (trials <= 0) return false;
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
inline double loss_search(const Primitives &, const std::string &, const std::string &, int, int,
                          double, int);

template <class Table>
inline double search_pair(const Primitives &parts, const std::string &x, const std::string &y, int k, int j,
                          double cap, int first_budget = 0) {
    constexpr int D = Table::levels;
    auto suffix = estimates<Table>(parts, x, y, k, j, cap);
    int low = INF;
    for (int z = 0; z <= 8; ++z)
        for (int a = 0; a < D; ++a)
            for (int b = 0; b < D; ++b) low = std::min(low, a + b + suffix.front().tail[z][a][b]);
    std::vector<Estimate<Table>> rev;
    auto px = std::string(x.rbegin(), x.rend()), py = std::string(y.rbegin(), y.rend());
    for (int budget = std::max(first_budget, (low + 1) / 2); budget <= cap; ++budget) {
        if (!parts.segmental && budget >= 4 && budget <= 30 && x.size() <= 128) {
            if (diagram::feasible(parts, x, y, k, j, budget, suffix)) return budget;
            continue;
        }
        if (parts.segmental && budget >= 4) {
            // On short chromosomes, distinguish saturated copy numbers
            // before enumerating medium budgets. Rebuild the suffix
            // because the small projection cannot distinguish plateaus.
            if constexpr (std::is_same_v<Table, DepthTable>) {
                if (budget >= 7 && x.size() <= 128)
                    return search_pair<PlateauTable>(parts, x, y, k, j, cap, budget);
            }
            // A narrow diagram often supplies a witness before explicit
            // interval assignments. Only the full diagram can reject.
            if ((budget >= 7 || x.size() <= 128) && budget <= 30 &&
                diagram::feasible(parts, x, y, k, j, budget, suffix, diagram::Trial::Units))
                return budget;
            if constexpr (!std::is_same_v<Table, LossTable>) {
                if (budget <= 10 && x.size() <= 128) {
                    // The stronger loss projection is worthwhile only
                    // after these cheaper diagram proofs fail.
                    if (budget >= 7 &&
                        diagram::feasible(parts, x, y, k, j, budget, suffix, diagram::Trial::BothASA))
                        return budget;
                    if (diagram::feasible(parts, x, y, k, j, budget, suffix)) return budget;
                    continue;
                }
                if (pair_feasible(parts, x, y, k, j, budget, 16, suffix)) return budget;
                if (x.size() <= 128) return loss_search(parts, x, y, k, j, cap, budget);
            } else {
                if (budget <= 30) {
                    // All trials use the same forward loss projection.
                    // Increasing the number of allowed stages can find
                    // a witness without expanding the full diagram.
                    for (auto mode : {diagram::Trial::RightASA, diagram::Trial::LeftASA,
                                      diagram::Trial::BothASA})
                        if (diagram::feasible(parts, x, y, k, j, budget, suffix, mode))
                            return budget;
                    if (budget >= 12 && (k || j)) {
                        if (diagram::feasible(parts, x, y, k, j, budget, suffix, diagram::Trial::LastA))
                            return budget;
                        if (budget >= 14 &&
                            diagram::feasible(parts, x, y, k, j, budget, suffix, diagram::Trial::LastASA))
                            return budget;
                    }
                    if (diagram::feasible(parts, x, y, k, j, budget, suffix)) return budget;
                    continue;
                }
            }
            if (rev.empty()) rev = estimates<Table>(parts, px, py, k, j, cap);
            if (pair_feasible(parts, px, py, k, j, budget, 40, rev)) return budget;
            if (pair_feasible(parts, x, y, k, j, budget, 96, suffix)) return budget;
            if (pair_feasible(parts, px, py, k, j, budget, 160, rev)) return budget;
            if (budget >= 6) {
                for (auto mode : {Witness::FinalUnits, Witness::LocalDoublings})
                    if (pair_feasible<Table>(parts, x, y, k, j, budget, 200, suffix, nullptr, mode))
                        return budget;
                if (pair_feasible<Table>(parts, px, py, k, j, budget, 200, rev, nullptr,
                                         Witness::LocalDoublings))
                    return budget;
            }
        }
        if (pair_feasible(parts, x, y, k, j, budget, 0, suffix, rev.empty() ? nullptr : &rev)) return budget;
    }
    return infinity;
}
// Limit the dense relaxation to the next few budgets. Rebuild it
// before exceeding that range, so no clipped estimate is reused.
inline double loss_search(const Primitives &p, const std::string &x, const std::string &y,
                          int k, int j, double cap, int first) {
    for (;;) {
        double horizon = first <= 30 ? std::min(cap, double(first + 2)) : cap;
        double result = search_pair<LossTable>(p, x, y, k, j, horizon, first);
        if (std::isfinite(result) || horizon >= cap) return result;
        first = int(horizon) + 1;
    }
}

inline double pair_cost(const Model &m, const std::string &x, const std::string &y, int k, int j,
                        double cap) {
    if (cap < 0 || x.empty()) return cap < 0 ? infinity : 0.;
    if (cap <= 2 || x.size() <= 2)
        return messages(m, {linear(x), 0, int(x.size())}, {linear(y), 0, int(y.size())}, k, j, false, cap,
                        false, false)
            .cost;
    // For short inputs the loss projection supersedes the plateau
    // projection on difficult budgets. Longer inputs keep frontiers.
    if (x.size() > 128 && cap >= 7) return search_pair<PlateauTable>(*m.passes, x, y, k, j, cap);
    return search_pair<DepthTable>(*m.passes, x, y, k, j, cap);
}
} // namespace passes
