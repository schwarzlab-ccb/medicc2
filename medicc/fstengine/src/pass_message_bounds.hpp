#pragma once
#include "pass_depth.hpp"
#include <map>

namespace passes {
// Once a repeated child column maps an ordered layer to itself, store
// its exact arcs once and reuse them until the next column change.
// Child states are numbered within each layer to test this equivalence.
// Traceback still takes every original step. This preserves parent
// profiles that change even within a run of identical child symbols.
struct RunLayers {
    const Vec &f;
    Layers ls;
    std::vector<int> rank, arc, width;
    explicit RunLayers(const Message &m) : f(m.fst), ls(layers(m)), rank(f.NumStates()), arc(f.NumStates()) {
        for (auto &row : ls.states) {
            int w = 0;
            for (size_t j = 0; j < row.size(); ++j) {
                rank[row[j]] = int(j);
                arc[row[j]] = w;
                w += int(f.NumArcs(row[j]));
            }
            width.push_back(w);
        }
    }
    bool same(int i, int j) const {
        auto &a = ls.states[i], &b = ls.states[j];
        if (a.size() != b.size() || ls.states[i + 1].size() != ls.states[j + 1].size()) return false;
        for (size_t s = 0; s < a.size(); ++s) {
            if (f.NumArcs(a[s]) != f.NumArcs(b[s])) return false;
            for (fst::ArcIterator<Vec> x(f, a[s]), y(f, b[s]); !x.Done(); x.Next(), y.Next()) {
                auto &u = x.Value(), &v = y.Value();
                if (u.ilabel != v.ilabel || rank[u.nextstate] != rank[v.nextstate]) return false;
            }
        }
        return true;
    }
};

// Project the two interval vectors at a cut onto their depths, preserving
// each child's acceptor state, the two observed symbols and the parent CN.
// Adjacent projected cuts can relax how depths are distributed among
// stages. This can only lower the remaining cost. In runs of identical
// label masks omit all but the first future informative column in this
// bound, following every child path to its endpoint. The exact search
// below still visits the omitted columns. Skipping columns in the bound
// is safe by the triangle inequality for active interval vectors.
struct MessageBounds {
    static constexpr int d = DepthTable::D;
    struct Tail {
        int suffix[9][d][d], low[9], best;
    };
    struct Label {
        int z, x, y, cost;
    };
    using Options = std::vector<int>;
    // Arc-pair index at each layer -> relaxed tail shared across this run.
    std::vector<Options> index;
    std::vector<Tail> tails;
    int lower = 0;
    // Every projected transition can pay at most the true number of
    // endpoints between these two positions. A clipped depth bucket
    // only weakens the lower bound on closures at chromosome end.
    void extend(const DepthTable &t, int x, int y, int k, int j, bool directed, const Options &jump,
                std::vector<std::vector<Label>> &labels) {
        std::vector<Label> options;
        for (int dest : jump) {
            const auto &w = labels[dest];
            options.insert(options.end(), w.begin(), w.end());
        }
        std::sort(options.begin(), options.end(), [](auto a, auto b) { return a.cost < b.cost; });
        auto &s = tails.emplace_back();
        auto &list = labels.emplace_back();
        s.best = INF;
        for (int z = 0; z < 9; ++z) {
            s.low[z] = INF;
            for (int da = 0; da < d; ++da)
                for (int db = 0; db < d; ++db) {
                    auto &best = s.suffix[z][da][db];
                    best = INF;
                    if ((directed && (z != x || da)) || t.single[k][z][x][da] == 255 ||
                        t.single[j][z][y][db] == 255)
                        continue;
                    if (options.empty())
                        best = da + db;
                    else
                        for (auto q : options) {
                            if (q.cost >= best) break;
                            int ca = t.edge[k][z][q.z][x * d + da][q.x];
                            int cb = t.edge[j][z][q.z][y * d + db][q.y];
                            best = std::min(best, q.cost + ca + cb);
                            if (best == da + db) break;
                        }
                    list.push_back({z, x * d + da, y * d + db, best});
                    s.low[z] = std::min(s.low[z], best);
                    s.best = std::min(s.best, best);
                }
        }
    }

    static size_t position(const RunLayers &l, const RunLayers &r, int i, int u, int v,
                           const fst::ArcIterator<Vec> &a, const fst::ArcIterator<Vec> &b) {
        return (l.arc[u] + a.Position()) * r.width[i] + r.arc[v] + b.Position();
    }

    MessageBounds(const Primitives &p, const std::vector<int> &lm, const std::vector<int> &rm, int k, int j,
                  bool directed, const RunLayers &l, const RunLayers &r) {
        // Limit only the optional bound. Wide layers or large linked
        // messages keep the original unrestricted search and boundaries.
        size_t size = 0;
        for (size_t i = 0; i < lm.size(); ++i) {
            size_t a = l.width[i], b = r.width[i];
            size += a * b;
            if (a * b > 128 || size > 150000) return;
        }
        index.resize(lm.size());
        const auto &t = depth_table(p);
        std::vector<Options> next(l.ls.states.back().size() * r.ls.states.back().size());
        std::vector<std::vector<Label>> labels;
        std::map<std::pair<int, Options>, int> cache;
        for (int i = int(lm.size()) - 1; i >= 0; --i) {
            const auto &left = l.ls.states[i], &right = r.ls.states[i];
            std::vector<Options> here(left.size() * right.size());
            if (lm[i] == X_BIT) {
                next.swap(here);
                continue;
            }
            bool first = !i || lm[i - 1] != lm[i] || rm[i - 1] != rm[i];
            // In one run different positions can have the same choices
            // after skipping duplicates. Share their projected tails.
            if (i + 1 == int(lm.size()) || lm[i + 1] != lm[i] || rm[i + 1] != rm[i]) cache.clear();
            index[i].resize(l.width[i] * r.width[i]);
            int cost = INF;
            for (int u : left)
                for (int v : right) {
                    auto &choices = here[l.rank[u] * right.size() + r.rank[v]];
                    for (fst::ArcIterator<Vec> a(l.f, u); !a.Done(); a.Next())
                        for (fst::ArcIterator<Vec> b(r.f, v); !b.Done(); b.Next()) {
                            int x = a.Value().ilabel - 1, y = b.Value().ilabel - 1;
                            int pos = l.rank[a.Value().nextstate] * int(r.ls.states[i + 1].size()) +
                                      r.rank[b.Value().nextstate];
                            auto &jump = next[pos];
                            auto [it, fresh] =
                                cache.emplace(std::make_pair(x * 9 + y, jump), int(tails.size()));
                            int id = it->second;
                            if (fresh) {
                                if (tails.size() >= 4096) {
                                    index.clear();
                                    tails.clear();
                                    lower = 0;
                                    return;
                                }
                                extend(t, x, y, k, j, directed, jump, labels);
                            }
                            index[i][position(l, r, i, u, v, a, b)] = id;
                            if (first)
                                choices.push_back(id);
                            else
                                choices.insert(choices.end(), jump.begin(), jump.end());
                        }
                    std::sort(choices.begin(), choices.end());
                    choices.erase(std::unique(choices.begin(), choices.end()), choices.end());
                    if (!i || lm[i - 1] == X_BIT)
                        for (int id : choices)
                            for (auto q : labels[id]) cost = std::min(cost, q.x % d + q.y % d + q.cost);
                }
            if (!i || lm[i - 1] == X_BIT) lower = std::min(INF, lower + cost);
            next.swap(here);
        }
    }
};

} // namespace passes
