#pragma once
#include "pass_message_bounds.hpp"
#include "pass_suffix.hpp"
#include <map>
#include "pass_trace.hpp"

namespace passes {
// Walk the two child acceptors in lockstep. Each branch has its own ASASA
// states. A join chooses a parent z and emits it. Resolve fixes the parent
// and emits the symbol of the child. Message weights are all zero.
struct Entry {
    int l, r, cost;
    Key a, b;
    std::vector<std::pair<int, int>> incoming;
};
using Entries = std::vector<Entry>;

inline void remember(Entries &out, int l, int r, int cost, const Key &a, const Key &b, int source, int symbol,
                     bool ties) {
    std::pair<int, int> edge{source, symbol};
    for (auto &t : out) {
        if (l != t.l || r != t.r) continue;
        int penalty = distance(t.a, a) + distance(t.b, b);
        bool duplicate = !ties || t.incoming.front() == edge;
        if (t.cost + penalty < cost || (duplicate && t.cost + penalty == cost)) return;
        if (penalty == 0) {
            if (t.cost > cost) {
                t.cost = cost;
                t.incoming.clear();
            }
            if (std::find(t.incoming.begin(), t.incoming.end(), edge) == t.incoming.end())
                t.incoming.push_back(edge);
            return;
        }
    }
    out.push_back({l, r, cost, a, b, {edge}});
}

// If one child changes and the other stays at a positive CN, the
// unchanged arm cannot use a strictly increasing map of the ancestor.
// At zero boundary cost all stage depths are fixed. On positive output
// the only possible plateau comes from saturation at 8, followed by at
// least 8-cn losses (and a local doubling if this arm has no WGD).
inline int plateau(int a, int b, int row) {
    if (a == b) return 0;
    if (a / 9 == b / 9 && a / 9) return 8 - a / 9 + (row / 3 == 0);
    if (a % 9 == b % 9 && a % 9) return 8 - a % 9 + (row % 3 == 0);
    return 0;
}

// Relax the two acceptors to per-column label masks. Each event interval
// has two ends, so independent minima at the remaining boundaries provide
// a lower bound. Separators close all intervals at the preceding bin.
struct Boundary {
    int cost = 0, depth = 0;
};
inline std::vector<Boundary> remaining(const std::vector<int> &lm, const std::vector<int> &rm, int row,
                                       const BoundTables &tables, bool directed) {
    std::vector<Boundary> bounds(lm.size());
    std::vector<int> next, here;
    for (int i = int(lm.size()) - 1; i >= 0; --i) {
        if ((lm[i] & X_BIT) || (rm[i] & X_BIT)) {
            if (lm[i] != X_BIT || rm[i] != X_BIT) throw std::runtime_error("Mixed separator column");
            next.clear();
            continue;
        }
        int end = INF, depth = INF;
        here.clear();
        for (unsigned left = lm[i]; left; left &= left - 1) {
            int a = __builtin_ctz(left);
            for (unsigned right = rm[i]; right; right &= right - 1) {
                int b = __builtin_ctz(right);
                here.push_back(a * 9 + b);
                if (next.empty()) end = std::min(end, int(tables.end[row][a * 9 + b]));
                for (int q : next) {
                    int d = tables.edge[row][(a * 9 + q / 9) * 81 + b * 9 + q % 9];
                    end = std::min(end, d);
                    if (!directed && !d) depth = std::min(depth, plateau(a * 9 + b, q, row));
                }
            }
        }
        // The last bin already pays for closing the chromosome in Bin.
        // Transfer its lower bound to the preceding cut.
        if (next.empty()) {
            if (i && lm[i - 1] != X_BIT) bounds[i - 1].cost = end;
        } else {
            bounds[i].cost += end;
            if (depth != INF) bounds[i].depth = depth;
        }
        next.swap(here);
    }
    return bounds;
}

inline int repeat(const RunLayers &l, const RunLayers &r, const Entries &before, Entries &after,
                  const std::vector<int> &suffix, const std::vector<int> &lm, int i,
                  const MessageBounds *projected) {
    if (i + 2 >= int(lm.size()) || before.size() != after.size() || lm[i] == X_BIT) return i;
    for (size_t t = 0; t < before.size(); ++t) {
        const auto &a = before[t], &b = after[t];
        if (l.rank[a.l] != l.rank[b.l] || r.rank[a.r] != r.rank[b.r] || a.cost != b.cost || a.a != b.a ||
            a.b != b.b)
            return i;
    }
    int start = i;
    while (i + 2 < int(lm.size()) && lm[i + 2] != X_BIT && suffix[i + 1] == suffix[start] &&
           (!projected || projected->index[i + 1] == projected->index[start]) && l.same(start, i + 1) &&
           r.same(start, i + 1))
        ++i;
    if (i > start)
        for (auto &q : after) {
            q.l = l.ls.states[i + 1][l.rank[q.l]];
            q.r = r.ls.states[i + 1][r.rank[q.r]];
        }
    return i;
}

// Exact key lookup avoids a full layer scan on large tied languages.
// Only strictly cheaper entries at the same pair of child states can
// dominate a distinct key, as its active vectors differ by at least one.
struct EntryKey {
    int l, r;
    Key a, b;
    bool operator==(const EntryKey &x) const {
        return l == x.l && r == x.r && a == x.a && b == x.b;
    }
    struct Hash {
        size_t operator()(const EntryKey &x) const {
            uint64_t v = uint64_t(x.l) << 32 | unsigned(x.r);
            for (auto k : {x.a[0], x.a[1], x.a[2], x.b[0], x.b[1], x.b[2]}) v = v * 19234301ULL + k;
            return v ^ (v >> 33);
        }
    };
};
struct EntryIndex {
    bool exact_only = false;
    std::unordered_map<EntryKey, int, EntryKey::Hash> exact;
    std::unordered_map<uint64_t, std::map<int, std::vector<int>>> groups;
    static uint64_t id(int l, int r) {
        return uint64_t(l) << 32 | unsigned(r);
    }
    void add(const Entries &out, int i) {
        const auto &t = out[i];
        exact.emplace(EntryKey{t.l, t.r, t.a, t.b}, i);
        if (!exact_only) groups[id(t.l, t.r)][t.cost].push_back(i);
    }
    void insert(Entries &out, int l, int r, int cost, const Key &a, const Key &b, int source, int symbol,
                bool ties) {
        if (out.size() < 40) {
            remember(out, l, r, cost, a, b, source, symbol, ties);
            return;
        }
        if (exact.empty())
            for (int i = 0; i < int(out.size()); ++i) add(out, i);
        std::pair<int, int> edge{source, symbol};
        auto eq = exact.find({l, r, a, b});
        if (eq != exact.end()) {
            auto &t = out[eq->second];
            if (t.cost < cost || (t.cost == cost && !ties)) return;
            if (t.cost > cost) {
                t.cost = cost;
                t.incoming.clear();
                // Earlier buckets can keep the stale index. When testing
                // dominance the current cost is always read from the entry.
                if (!exact_only) groups[id(l, r)][cost].push_back(eq->second);
            }
            if (std::find(t.incoming.begin(), t.incoming.end(), edge) == t.incoming.end())
                t.incoming.push_back(edge);
            return;
        }
        if (!exact_only) {
            for (const auto &[c, ids] : groups[id(l, r)]) {
                if (c >= cost) break;
                for (int i : ids) {
                    auto &t = out[i];
                    int penalty = distance(t.a, a) + distance(t.b, b);
                    if (t.cost + penalty < cost ||
                        (t.cost + penalty == cost && (!ties || t.incoming.front() == edge)))
                        return;
                }
            }
        }
        out.push_back({l, r, cost, a, b, {edge}});
        add(out, int(out.size()) - 1);
    }
};

inline Search messages(const Model &m, const Message &l, const Message &r, int k, int j, bool directed,
                       double cap, bool ties, bool retain = true) {
    if (cap < 0) return {};
    const int row = directed ? j : 3 * k + j;
    const auto tables = bound_tables(m, directed);
    auto lm = column_masks(l), rm = column_masks(r);
    // If all possible child words stay positive, each L,G pair can
    // use the negative and positive parts of its net change. This keeps
    // the same parent and child words without increasing total variation.
    auto positive = [](const auto &masks) {
        return std::none_of(masks.begin(), masks.end(), [](int s) { return s & 1; });
    };
    const bool positive_l = m.x2_gain && ties && positive(lm);
    const bool positive_r = m.x2_gain && ties && positive(rm);
    auto cancelled = [](const Key &key) {
        for (auto w : key)
            if (w & (w >> 8) & 0x000100010001ULL) return false;
        return true;
    };
    auto bounds = remaining(lm, rm, row, tables, directed);
    std::vector<int> suffix(l.length + 1);
    double low = lower_bound_message(lm, rm, row, tables);
    if (!std::isfinite(low) || low > cap) return {};
    // All finite paths have bounded cost, even if an input message is
    // unreachable and no finite feasible cost has been provided.
    cap = std::min(cap, 2.0 * 3 * 47 * l.length);
    std::unique_ptr<RunLayers> runl, runr;
    std::unique_ptr<MessageBounds> projected;
    bool tried = false, tried_wide = false, tried_losses = false;
    for (int budget = int(low); budget <= cap; ++budget) {
        // Small budgets are cheaper with the constant-time table bounds.
        if (!runl && ((budget >= 3 && l.length >= 4) || (budget >= 1 && l.length >= 12))) {
            runl = std::make_unique<RunLayers>(l);
            runr = std::make_unique<RunLayers>(r);
        }
        if (budget >= 3 && !tried && runl) {
            tried = true;
            projected = std::make_unique<MessageBounds>(*m.passes, lm, rm, k, j, directed, *runl, *runr);
            if (projected->index.empty())
                projected.reset();
            else
                budget = std::max(budget, (projected->lower + 1) / 2);
            if (budget > cap) break;
        }
        // For difficult joins retain the saturation bit, which can
        // distinguish a flat amplified segment from an unmodified one.
        if (projected && !tried_wide && !directed && budget >= 6 &&
            projected->tails.size() <= MessageBounds::plateau_limit(*m.passes)) {
            tried_wide = true;
            auto wide = std::make_unique<MessageBounds>(*m.passes, lm, rm, k, j, false, *runl, *runr,
                                                        MessageBounds::Projection::Saturation);
            if (!wide->index.empty()) {
                budget = std::max(budget, (wide->lower + 1) / 2);
                if (budget > cap) break;
                projected = std::move(wide);
            }
        }
        for (int i = l.length - 1; i >= 0; --i)
            suffix[i] = suffix[i + 1] + bounds[i].cost + (bounds[i].depth > budget);
        if (suffix[0] > 2 * budget) continue;
        ReverseSuffix reverse(*m.passes, lm, rm, k, j, directed, budget);
        if (reverse.rejected) continue;
        std::vector<TraceLayer> trace(retain ? l.length + 1 : 0);
        size_t work = 0;
        Entries before, after;
        std::vector<int> alias(l.length + 1);
        std::iota(alias.begin(), alias.end(), 0);
        before.push_back({l.fst.Start(), r.fst.Start(), 0, {}, {}, {}});
        if (retain) trace[0].save(before);
        bool failed = false;
        for (int i = 0; i < l.length; ++i) {
            after.clear();
            // If a join grows large, also distinguish open losses after
            // the last WGD. Only the bound on future transitions changes.
            // Prior layers and their traceback arcs remain valid.
            if (tried_wide && !tried_losses && before.size() > 4096 &&
                projected->tails.size() <= MessageBounds::loss_limit) {
                tried_losses = true;
                auto losses = std::make_unique<MessageBounds>(*m.passes, lm, rm, k, j, false, *runl, *runr,
                                                              MessageBounds::Projection::Losses);
                if (!losses->index.empty()) projected = std::move(losses);
            }
            bool last = i + 1 == l.length || lm[i + 1] == X_BIT;
            auto cut = reverse.at(i);
            EntryIndex index;
            // The reverse filter already drops infeasible continuations.
            // Omit the quadratic dominance scan here. Retaining additional
            // keys is safe because equal states still merge their arcs.
            index.exact_only = cut != nullptr;
            int upper = 2 * budget - std::max(suffix[i], cut ? cut->root.cost : 0);
            for (int p = 0; p < int(before.size()); ++p) {
                const auto &node = before[p];
                for (fst::ArcIterator<Vec> li(l.fst, node.l); !li.Done(); li.Next())
                    for (fst::ArcIterator<Vec> ri(r.fst, node.r); !ri.Done(); ri.Next()) {
                        int u = li.Value().nextstate, v = ri.Value().nextstate;
                        int x = li.Value().ilabel - 1, y = ri.Value().ilabel - 1;
                        if (x == 9 || y == 9) {
                            if (x == y && node.cost <= upper)
                                index.insert(after, u, v, node.cost, {}, {}, p, 10, ties);
                            continue;
                        }
                        const MessageBounds::Tail *tail = nullptr;
                        if (projected) {
                            auto pos = MessageBounds::position(*runl, *runr, i, node.l, node.r, li, ri);
                            tail = &projected->tails[projected->index[i][pos]];
                        }
                        if (!last && tail && node.cost + tail->best > 2 * budget) continue;
                        Bin left, right;
                        if (!directed) left.prepare(*m.passes, node.a, k, x, last);
                        right.prepare(*m.passes, node.b, j, y, last);
                        for (int z = directed ? x : 0; z <= (directed ? x : 8); ++z) {
                            int minl = directed ? 0 : left.tail[0][z], minr = right.tail[0][z];
                            if (minl >= unreachable || minr >= unreachable) continue;
                            int best = node.cost + minl + minr;
                            if (best > upper) continue;
                            int sym = 1 + (directed ? y : z);
                            if (last) {
                                index.insert(after, u, v, best, {}, {}, p, sym, ties);
                                continue;
                            }
                            // A zero-change continuation dominates any edit for
                            // the same output symbol and incoming path.
                            int max_cost = best == node.cost ? best : upper;
                            int depth = distance(node.a, {}) + distance(node.b, {});
                            max_cost = std::min(max_cost, budget + (node.cost + depth) / 2);
                            if (tail) max_cost = std::min(max_cost, 2 * budget - tail->low[z]);
                            for (int d = best; d <= max_cost; ++d)
                                for (int a = minl; a <= (directed ? 0 : d - node.cost - minr); ++a) {
                                    // For this fixed parent and child label, an
                                    // unchanged arm can defer every edit until
                                    // the next bin at no extra boundary cost.
                                    if (ties && ((!minl && a) || (!minr && d - node.cost != a))) continue;
                                    auto push = [&](const Key &lhs) {
                                        if (positive_l && !cancelled(lhs)) return false;
                                        return right.each(z, d - node.cost - a, [&](const Key &rhs) {
                                            if (positive_r && !cancelled(rhs)) return false;
                                            int da = distance(lhs, {}), db = distance(rhs, {});
                                            if (d + da + db <= 2 * budget &&
                                                (!tail || d + tail->bound(*m.passes, lhs, rhs, da, db, k, j, z)
                                                              <= 2 * budget) &&
                                                (!cut || cut->fits(lhs, rhs, 2 * budget - d)))
                                                index.insert(after, u, v, d, lhs, rhs, p, sym, ties);
                                            return false;
                                        });
                                    };
                                    if (directed)
                                        push({});
                                    else
                                        left.each(z, a, push);
                                }
                        }
                    }
            }
            if (after.empty()) {
                failed = true;
                break;
            }
            int end = runl ? repeat(*runl, *runr, before, after, suffix, lm, i, projected.get()) : i;
            if (retain) {
                trace[end + 1].save(after);
                work += size_t(end - i + 1) * after.size();
                if (end > i)
                    std::fill(alias.begin() + i + 1, alias.begin() + end + 1, end + 1);
            }
            before.swap(after);
            i = end;
        }
        if (failed) continue;
        int best = INF;
        for (auto &t : before)
            if (l.fst.Final(t.l) != W::Zero() && r.fst.Final(t.r) != W::Zero()) best = std::min(best, t.cost);
        if (best >= INF) continue;
        Search out;
        out.cost = best / 2;
        if (!retain) return out;
        std::vector<int> ids(before.size(), -1);
        for (size_t t = 0; t < ids.size(); ++t) {
            auto &e = before[t];
            if (e.cost != best || l.fst.Final(e.l) == W::Zero() || r.fst.Final(e.r) == W::Zero()) continue;
            ids[t] = out.tight.AddState();
            out.tight.SetFinal(ids[t], W::One());
            if (!ties) break;
        }
        if (ties && m.x2_gain && work >= 50000) {
            auto dfa = trace_subsets(trace, alias, ids);
            if (dfa.Start() >= 0) {
                out.tight = std::move(dfa);
                check(out.tight);
                return out;
            }
        }
        for (int i = l.length; i > 0; --i) {
            std::vector<int> prev(trace[alias[i - 1]].size(), -1);
            if (ties && prev.size() >= 16) {
                // Entries with identical labelled successors accept the
                // same suffix language. Share them before determinization.
                using Edges = std::vector<std::pair<int, int>>;
                std::vector<Edges> outgoing(prev.size());
                for (size_t q = 0; q < ids.size(); ++q)
                    if (ids[q] >= 0)
                        for (auto [src, lab] : trace[alias[i]].incoming(q))
                            outgoing[src].emplace_back(lab, ids[q]);
                std::map<Edges, int> unique;
                for (size_t p = 0; p < outgoing.size(); ++p) {
                    auto &edges = outgoing[p];
                    if (edges.empty()) continue;
                    std::sort(edges.begin(), edges.end());
                    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
                    auto [it, fresh] = unique.emplace(std::move(edges), -1);
                    if (fresh) {
                        it->second = out.tight.AddState();
                        for (auto [lab, dst] : it->first)
                            out.tight.AddArc(it->second, Arc(lab, lab, W::One(), dst));
                    }
                    prev[p] = it->second;
                }
                ids.swap(prev);
                continue;
            }
            for (size_t q = 0; q < ids.size(); ++q)
                if (ids[q] >= 0) {
                    for (auto [src, lab] : trace[alias[i]].incoming(q)) {
                        if (prev[src] < 0) prev[src] = out.tight.AddState();
                        out.tight.AddArc(prev[src], Arc(lab, lab, W::One(), ids[q]));
                        if (!ties) break;
                    }
                }
            ids.swap(prev);
        }
        out.tight.SetStart(ids[0]);
        check(out.tight);
        return out;
    }
    return {};
}
} // namespace passes
