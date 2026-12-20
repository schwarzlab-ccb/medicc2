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
    enum class Projection { Depth, Saturation, Losses };
    static constexpr size_t loss_limit = 256;
    static size_t plateau_limit(const Primitives &p) {
        // A 22 x 22 table per parent is much smaller than the full
        // frontier of tied segmental histories that it can prune.
        // At 4,096 tails this stores at most 69 MiB of suffix costs.
        return p.segmental ? 4096 : 512;
    }
    struct Tail {
        int low[9], best;
        std::vector<int> suffix;

        template <class Table>
        int marked(const Primitives &p, const Key &a, const Key &b, int k, int j, int z) const {
            constexpr int n = Table::D;
            int x = marked_depth<Table>(p, a, k, z);
            int y = marked_depth<Table>(p, b, j, z);
            return suffix[(z * n + x) * n + y];
        }

        int bound(const Primitives &p, const Key &a, const Key &b, int da, int db,
                  int k, int j, int z) const {
            constexpr int d = DepthTable::D;
            if (suffix.size() == 9 * d * d)
                return suffix[(z * d + std::min(d - 1, da)) * d + std::min(d - 1, db)];
            if (suffix.size() == 9 * PlateauTable::D * PlateauTable::D)
                return marked<PlateauTable>(p, a, b, k, j, z);
            return marked<LossTable>(p, a, b, k, j, z);
        }
    };
    struct Label {
        int z, x, y, cost;
    };
    // A nonnegative option indexes a projected tail. At X no intervals
    // survive. Encode the minimum cost of later chromosomes as -1-cost
    // so the run cache distinguishes exits with different continuations.
    using Options = std::vector<int>;
    // Arc-pair index at each layer -> relaxed tail shared across this run.
    std::vector<Options> index;
    std::vector<Tail> tails;
    int lower = 0;
    // Every projected transition can pay at most the true number of
    // endpoints between these two positions. A clipped depth bucket
    // only weakens the lower bound on closures at chromosome end.
    template <class Table>
    void extend(const Table &t, int x, int y, int k, int j, bool directed, const Options &jump,
                std::vector<std::vector<Label>> &labels) {
        constexpr int d = Table::D;
        std::vector<Label> options;
        int terminal = jump.empty() ? 0 : INF;
        for (int dest : jump) {
            if (dest < 0) {
                terminal = std::min(terminal, -1 - dest);
                continue;
            }
            const auto &w = labels[dest];
            options.insert(options.end(), w.begin(), w.end());
        }
        std::sort(options.begin(), options.end(), [](auto a, auto b) { return a.cost < b.cost; });
        auto &s = tails.emplace_back();
        auto &list = labels.emplace_back();
        s.suffix.assign(9 * d * d, INF);
        s.best = INF;
        for (int z = 0; z < 9; ++z) {
            s.low[z] = INF;
            for (int da = 0; da < d; ++da) {
                if ((directed && (z != x || da)) || t.single[k][z][x][da] == 255) continue;
                auto row = s.suffix.data() + (z * d + da) * d;
                // With many possible suffixes, relax a whole row of
                // right-arm depths at a time. Reversing a boundary
                // transposes its costs, so the inner reads are adjacent.
                // Keep the scalar early exit for sparse layers.
                bool dense = Table::marked && options.size() >= 96;
                if (dense) {
                    for (auto q : options) {
                        auto cost = q.cost + t.edge[k][z][q.z][x * d + da][q.x];
                        auto edge = t.edge[j][q.z][z][q.y] + y * d;
                        for (int db = 0; db < d; ++db)
                            row[db] = std::min(row[db], cost + edge[db]);
                    }
                }
                for (int db = 0; db < d; ++db) {
                    auto &best = row[db];
                    if (t.single[j][z][y][db] == 255) {
                        best = INF;
                        continue;
                    }
                    int depth = da % Table::levels + db % Table::levels;
                    best = std::min(best, depth + terminal);
                    if (!dense)
                        for (auto q : options) {
                            if (q.cost >= best) break;
                            int ca = t.edge[k][z][q.z][x * d + da][q.x];
                            int cb = t.edge[j][z][q.z][y * d + db][q.y];
                            best = std::min(best, q.cost + ca + cb);
                            if (best == depth) break;
                        }
                    list.push_back({z, x * d + da, y * d + db, best});
                    s.low[z] = std::min(s.low[z], best);
                    s.best = std::min(s.best, best);
                }
            }
        }
    }

    static size_t position(const RunLayers &l, const RunLayers &r, int i, int u, int v,
                           const fst::ArcIterator<Vec> &a, const fst::ArcIterator<Vec> &b) {
        return (l.arc[u] + a.Position()) * r.width[i] + r.arc[v] + b.Position();
    }

    MessageBounds(const Primitives &p, const std::vector<int> &lm, const std::vector<int> &rm, int k, int j,
                  bool directed, const RunLayers &l, const RunLayers &r,
                  Projection projection = Projection::Depth) {
        if (projection == Projection::Losses)
            build<LossTable>(p, lm, rm, k, j, directed, l, r, loss_limit);
        else if (projection == Projection::Saturation)
            build<PlateauTable>(p, lm, rm, k, j, directed, l, r, plateau_limit(p));
        else
            build<DepthTable>(p, lm, rm, k, j, directed, l, r, 4096);
    }

    template <class Table>
    void build(const Primitives &p, const std::vector<int> &lm, const std::vector<int> &rm, int k, int j,
               bool directed, const RunLayers &l, const RunLayers &r, size_t limit) {
        // Limit only the optional bound. Wide layers or large linked
        // messages keep the original unrestricted search and boundaries.
        size_t size = 0;
        for (size_t i = 0; i < lm.size(); ++i) {
            size_t a = l.width[i], b = r.width[i];
            size += a * b;
            if (a * b > 2048 || size > 1000000) return;
        }
        index.resize(lm.size());
        const auto &t = depth_table<Table>(p);
        std::vector<Options> next(l.ls.states.back().size() * r.ls.states.back().size());
        std::vector<std::vector<Label>> labels;
        std::map<std::pair<int, Options>, int> cache;
        // Minimum cost from a chromosome start, conditional on both
        // child states. Count the openings at this boundary exactly once.
        auto initial = [&](const Options &ids) {
            if (ids.empty()) return 0;
            int value = INF;
            for (int id : ids) {
                if (id < 0)
                    value = std::min(value, -1 - id);
                else
                    for (const auto &q : labels[id])
                        value = std::min(value, q.x % Table::levels + q.y % Table::levels + q.cost);
            }
            return value;
        };
        for (int i = int(lm.size()) - 1; i >= 0; --i) {
            const auto &left = l.ls.states[i], &right = r.ls.states[i];
            std::vector<Options> here(left.size() * right.size());
            if (lm[i] == X_BIT) {
                // A tied child can couple several chromosomes. Follow
                // the separator arcs before resetting the interval counts.
                for (int u : left)
                    for (int v : right) {
                        int cost = INF;
                        for (fst::ArcIterator<Vec> a(l.f, u); !a.Done(); a.Next())
                            for (fst::ArcIterator<Vec> b(r.f, v); !b.Done(); b.Next()) {
                                int pos = l.rank[a.Value().nextstate] * int(r.ls.states[i + 1].size()) +
                                          r.rank[b.Value().nextstate];
                                cost = std::min(cost, initial(next[pos]));
                            }
                        here[l.rank[u] * right.size() + r.rank[v]].push_back(-1 - cost);
                    }
                next.swap(here);
                continue;
            }
            bool first = !i || lm[i - 1] != lm[i] || rm[i - 1] != rm[i];
            // In one run different positions can have the same choices
            // after skipping duplicates. Share their projected tails.
            if (i + 1 == int(lm.size()) || lm[i + 1] != lm[i] || rm[i + 1] != rm[i]) cache.clear();
            index[i].resize(l.width[i] * r.width[i]);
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
                                if (tails.size() >= limit) {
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
                }
            next.swap(here);
        }
        if (!next.empty()) lower = initial(next.front());
    }
};

} // namespace passes
