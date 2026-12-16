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

// Relax the two acceptors to per-column label masks. Each event interval
// has two ends, so independent minima at the remaining boundaries provide
// a lower bound. Separators close all intervals at the preceding bin.
inline std::vector<int> remaining(const Message &l, const Message &r, int row,
                                  const BoundTables &tables) {
    auto lm = column_masks(l), rm = column_masks(r);
    std::vector<int> suffix(l.length + 1);
    std::vector<int> next;
    for (int i = l.length - 1; i >= 0; --i) {
        if ((lm[i] & X_BIT) || (rm[i] & X_BIT)) {
            if (lm[i] != X_BIT || rm[i] != X_BIT) throw std::runtime_error("Mixed separator column");
            next.clear();
            suffix[i] = suffix[i+1];
            continue;
        }
        int end = INF;
        std::vector<int> here;
        for (int a = 0; a <= 8; ++a) if (lm[i] & (1 << a))
            for (int b = 0; b <= 8; ++b) if (rm[i] & (1 << b)) {
                here.push_back(a*9+b);
                for (int q : next)
                    end = std::min(end, int(tables.edge[row][(a*9+q/9)*81+b*9+q%9]));
            }
        suffix[i] = suffix[i+1] + (next.empty() ? 0 : end);
        next.swap(here);
    }
    return suffix;
}

inline Search messages(const Model &m, const Message &l, const Message &r, int k, int j,
                       bool directed, double cap, bool ties, bool retain = true) {
    if (cap < 0) return {};
    const int row = directed ? j : 3*k+j;
    const auto tables = bound_tables(m, directed);
    auto lm = column_masks(l), rm = column_masks(r);
    auto suffix = remaining(l, r, row, tables);
    double low = lower_bound_message(lm, rm, row, tables);
    if (!std::isfinite(low) || low > cap) return {};
    // All finite paths have bounded cost, even if an input message is
    // unreachable and no finite feasible cost has been provided.
    cap = std::min(cap, 2.0 * 3 * 47 * l.length);
    for (int budget = int(low); budget <= cap; ++budget) {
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
                            for (int d = best; d <= upper; ++d)
                                for (int a = minl; a <= (directed ? 0 : d-node.cost-minr); ++a) {
                                    auto push = [&](const Key &lhs) {
                                        return right.each(z,d-node.cost-a,[&](const Key &rhs) {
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
