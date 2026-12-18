#pragma once
#include "passes.hpp"

namespace passes {
// Walk the two child acceptors in lockstep. Each branch has its own ASASA
// states. A join chooses a parent z and emits it. Resolve fixes the parent
// and emits the symbol of the child. Message weights are all zero.
struct Entry {
    int l, r, cost;
    Key a, b;
    std::vector<std::pair<int,int>> incoming;
};
using Entries = std::vector<Entry>;

inline void remember(Entries &out, int l, int r, int cost, const Key &a, const Key &b,
                     int source, int symbol, bool ties) {
    std::pair<int,int> edge{source, symbol};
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
        for (int a = 0; a <= 8; ++a)
            if (lm[i] & (1 << a))
                for (int b = 0; b <= 8; ++b)
                    if (rm[i] & (1 << b)) {
                        here.push_back(a * 9 + b);
                        if (next.empty()) end = std::min(end, int(tables.end[row][a * 9 + b]));
                        for (int q : next) {
                            int d = tables.edge[row][(a * 9 + q / 9) * 81 + b * 9 + q % 9];
                            end = std::min(end, d);
                            if (!directed && !d) depth = std::min(depth, plateau(a * 9 + b, q, row));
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

inline Search messages(const Model &m, const Message &l, const Message &r, int k, int j, bool directed,
                       double cap, bool ties, bool retain = true) {
    if (cap < 0) return {};
    const int row = directed ? j : 3 * k + j;
    const auto tables = bound_tables(m, directed);
    auto lm = column_masks(l), rm = column_masks(r);
    auto bounds = remaining(lm, rm, row, tables, directed);
    std::vector<int> suffix(l.length + 1);
    double low = lower_bound_message(lm, rm, row, tables);
    if (!std::isfinite(low) || low > cap) return {};
    // All finite paths have bounded cost, even if an input message is
    // unreachable and no finite feasible cost has been provided.
    cap = std::min(cap, 2.0 * 3 * 47 * l.length);
    for (int budget = int(low); budget <= cap; ++budget) {
        for (int i = l.length - 1; i >= 0; --i)
            suffix[i] = suffix[i+1] + bounds[i].cost + (bounds[i].depth > budget);
        if (suffix[0] > 2*budget) continue;
        std::vector<Entries> layers(l.length+1);
        layers[0].push_back({l.fst.Start(), r.fst.Start(), 0, {}, {}, {}});
        bool failed = false;
        for (int i = 0; i < l.length; ++i) {
            auto &before = layers[i], &after = layers[i+1];
            bool last = i+1 == l.length || lm[i+1] == X_BIT;
            int upper = 2*budget - suffix[i];
            for (int p = 0; p < int(before.size()); ++p) {
                const auto &node = before[p];
                for (fst::ArcIterator<Vec> li(l.fst, node.l); !li.Done(); li.Next())
                    for (fst::ArcIterator<Vec> ri(r.fst, node.r); !ri.Done(); ri.Next()) {
                        int u = li.Value().nextstate, v = ri.Value().nextstate;
                        int x = li.Value().ilabel-1, y = ri.Value().ilabel-1;
                        if (x == 9 || y == 9) {
                            if (x == y && node.cost <= upper)
                                remember(after,u,v,node.cost,{},{},p,10,ties);
                            continue;
                        }
                        Bin left, right;
                        if (!directed) left.prepare(*m.passes,node.a,k,x,last);
                        right.prepare(*m.passes,node.b,j,y,last);
                        for (int z = directed ? x : 0; z <= (directed ? x : 8); ++z) {
                            int minl = directed ? 0 : left.tail[0][z], minr = right.tail[0][z];
                            if (minl >= unreachable || minr >= unreachable) continue;
                            int best = node.cost + minl + minr;
                            if (best > upper) continue;
                            int sym = 1 + (directed ? y : z);
                            if (last) {
                                remember(after,u,v,best,{},{},p,sym,ties);
                                continue;
                            }
                            // A zero-change continuation dominates any edit for
                            // the same output symbol and incoming path.
                            int max_cost = best == node.cost ? best : upper;
                            int depth = distance(node.a,{}) + distance(node.b,{});
                            max_cost = std::min(max_cost, budget + (node.cost + depth)/2);
                            for (int d = best; d <= max_cost; ++d)
                                for (int a = minl; a <= (directed ? 0 : d-node.cost-minr); ++a) {
                                    auto push = [&](const Key &lhs) {
                                        return right.each(z,d-node.cost-a,[&](const Key &rhs) {
                                            if (d + distance(lhs,{}) + distance(rhs,{}) <= 2*budget)
                                                remember(after,u,v,d,lhs,rhs,p,sym,ties);
                                            return false;
                                        });
                                    };
                                    if (directed) push({});
                                    else left.each(z,a,push);
                                }
                        }
                    }
            }
            if (after.empty()) {failed = true; break;}
            if (!retain) Entries().swap(before);
        }
        if (failed) continue;
        int best = INF;
        for (auto &t : layers.back())
            if (l.fst.Final(t.l) != W::Zero() && r.fst.Final(t.r) != W::Zero())
                best = std::min(best, t.cost);
        if (best >= INF) continue;
        Search out;
        out.cost = best / 2;
        if (!retain) return out;
        std::vector<int> ids(layers.back().size(), -1);
        for (size_t t = 0; t < ids.size(); ++t) {
            auto &e = layers.back()[t];
            if (e.cost != best || l.fst.Final(e.l) == W::Zero() || r.fst.Final(e.r) == W::Zero())
                continue;
            ids[t] = out.tight.AddState();
            out.tight.SetFinal(ids[t], W::One());
            if (!ties) break;
        }
        for (int i = l.length; i > 0; --i) {
            std::vector<int> prev(layers[i-1].size(), -1);
            for (size_t q = 0; q < ids.size(); ++q) if (ids[q] >= 0) {
                for (auto [src, lab] : layers[i][q].incoming) {
                    if (prev[src] < 0) prev[src] = out.tight.AddState();
                    out.tight.AddArc(prev[src], Arc(lab,lab,W::One(),ids[q]));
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
}  // namespace passes
