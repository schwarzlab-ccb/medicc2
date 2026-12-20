#pragma once
#include "passes.hpp"
#include <cstring>

namespace passes {
// Relax a branch's vector of open intervals to its total depth (with
// an overflow bucket). Keep the common parent CN at every position.
// For each pair of neighbouring bins, find the cheapest transformation
// conditional on those two depths and the input and output symbols.
// Consecutive pairs can forget which stages held the intervals. This
// gives a lower bound, never a feasible score.
template <int Buckets, bool Saturation, int LossLevels = 1> struct DepthProjection {
    static constexpr int levels = Buckets;
    static constexpr bool marked = Saturation;
    static constexpr int D = levels * (marked ? 2 * LossLevels : 1), N = 9 * D;

    // The wider projection also remembers whether any D or S reached
    // the cap, including before the final WGD. A constant positive output
    // opposite a varying child can arise from just such a plateau. Keeping
    // this bit prevents two neighbouring cuts from assuming incompatible
    // saturation histories at the same depth.
    static int advance(int h, int state, int depth, int input, int output) {
        int d = std::min(levels - 1, state % levels + depth);
        if constexpr (marked) {
            bool hit = (state / levels) % 2;
            if (h && h % stages == 0) hit |= input == 8;
            if (h % stages % 3 == 2 && depth && output == 8) hit = true;
            if (hit) d += levels;
            if constexpr (LossLevels > 1) {
                // Keep the number of open losses in the final B. On
                // a WGD boundary the new B starts with its own losses.
                int losses = h % stages ? state / (2 * levels) : 0;
                if (h % stages % 3 == 0) losses += depth;
                d += 2 * levels * std::min(LossLevels - 1, losses);
            }
        }
        return d;
    }
    unsigned char edge[3][9][9][N][N];
    unsigned char single[3][9][9][D];

    explicit DepthProjection(const Primitives &p) {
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
        // A projected label moves independently on each side of the
        // bin boundary. Only the cost |l - r| couples the two moves.
        // Precompute each transition once, including the first L after
        // a WGD (index stages), which differs from the initial L.
        using Moves = std::vector<std::pair<int, int>>;
        auto moves = std::make_unique<Moves[]>(N * (stages + 1));
        for (int h = 0; h <= stages; ++h)
            for (int u = 0; u < N; ++u) {
                int x = h == stages ? p.doubled[u / D] : u / D;
                if (x < 0) continue;
                auto &row = moves[h * N + u];
                // Keep the existing projection layout. Six unused
                // stages are identities in the ordinary A block.
                if (!p.segmental && h % stages >= 2) {
                    row.emplace_back(u, 0);
                    continue;
                }
                for (auto [r, l] : steps[h % stages % 3][x])
                    row.emplace_back(r * D + advance(h, u % D, l, x, r), l);
            }
        // A state-pair transition is the same for all 45 unordered
        // parent pairs. Propagate their costs in contiguous byte lanes.
        constexpr int lanes = 48; // 45 costs padded to a multiple of 16
        // A stage costs at most eight boundaries. Leave room to add
        // eight even to an unreachable lane, without overflowing a byte.
        constexpr unsigned char missing = 255 - 8;
        static_assert(3 * stages * 8 < missing);
        struct Costs { unsigned char v[lanes]; };
        std::vector<Costs> cur(9 * 9), next;
        std::memset(cur.data(), missing, cur.size() * sizeof(Costs));
        std::vector<int> from;
        for (int a = 0, lane = 0; a < 9; ++a) {
            from.push_back(a * D);
            for (int b = a; b < 9; ++b)
                cur[a * 9 + b].v[lane++] = 0;
        }
        std::memset(single, 255, sizeof single);
        std::memset(edge, 255, sizeof edge);
        for (int h = 0; h < 3 * stages; ++h) {
            int phase = h && h % stages == 0 ? stages : h % stages;
            const auto *move = moves.get() + phase * N;
            // Compact both axes to reachable labels for this stage.
            // Only the exported tables use the full label numbering.
            std::vector<int> to;
            int id[N];
            std::fill_n(id, N, -1);
            for (int u : from)
                for (auto [r, l] : move[u])
                    if (id[r] < 0) {
                        id[r] = int(to.size());
                        to.push_back(r);
                    }
            int n = int(from.size()), m = int(to.size());
            next.resize(m * m);
            std::memset(next.data(), missing, next.size() * sizeof(Costs));
            for (int u = 0; u < n; ++u)
                for (auto [r, l] : move[from[u]]) {
                    Costs *row = next.data() + id[r] * m;
                    for (int v = 0; v < n; ++v) {
                        const auto &cost = cur[u * n + v];
                        for (auto [s, t] : move[from[v]]) {
                            auto &dst = row[id[s]];
                            int d = std::abs(l - t);
                            for (int lane = 0; lane < lanes; ++lane)
                                dst.v[lane] = std::min(dst.v[lane], static_cast<unsigned char>(cost.v[lane] + d));
                        }
                    }
                }
            if ((h + 1) % stages == 0) {
                int j = h / stages;
                for (int a = 0, lane = 0; a < 9; ++a)
                    for (int b = a; b < 9; ++b, ++lane) {
                        for (int u = 0; u < m; ++u)
                            for (int v = 0; v < m; ++v) {
                                auto val = next[u * m + v].v[lane];
                                if (val == missing) continue;
                                edge[j][a][b][to[u]][to[v]] = val;
                                if (a != b) edge[j][b][a][to[v]][to[u]] = val;
                            }
                        if (a == b)
                            for (int u = 0; u < N; ++u)
                                if (edge[j][a][a][u][u] == 0) single[j][a][u / D][u % D] = u % levels;
                    }
            }
            cur.swap(next);
            from.swap(to);
        }
    }
};

using DepthTable = DepthProjection<7, false>;
using PlateauTable = DepthProjection<11, true>;
using LossTable = DepthProjection<9, true, 5>;

template <class Table = DepthTable> inline const Table &depth_table(const Primitives &p) {
    if (!p.segmental) {
        if (p.doubled[8] < 0) {
            static const auto unit_uncapped = std::make_unique<const Table>(p);
            return *unit_uncapped;
        }
        static const auto unit_capped = std::make_unique<const Table>(p);
        return *unit_capped;
    }
    if (p.doubled[8] < 0) {
        static const auto uncapped = std::make_unique<const Table>(p);
        return *uncapped;
    }
    static const auto capped = std::make_unique<const Table>(p);
    return *capped;
}

// Use exactly the same projection for concrete interval assignments
// as in the two-bin dynamic program. A zero can carry nonzero depths.
template <class Table> inline int marked_depth(const Primitives &p, const Key &key, int k, int z) {
    int state = 0;
    for (int h = 0; h < (k + 1) * stages; ++h) {
        if (h && !(h % stages)) z = p.doubled[z];
        int a = active(key, h), v = z;
        if (a && z) {
            switch (h % stages % 3) {
            case 0:
                v = std::max(0, z - a);
                break;
            case 1:
                v = z + a;
                break;
            case 2:
                v = p.doubled[z];
                break;
            }
        }
        state = Table::advance(h, state, a, z, v);
        z = v;
    }
    return state;
}

// Small chromosomes only need the scalar depth table. The wider
// table is built lazily, once per cap mode, for more difficult pairs.
template <class Table> struct Estimate {
    static constexpr int D = Table::levels;
    int tail[9][D][D];
    // The coarse tail is sufficient for the parity test. Keep the
    // stronger, marked cost for checking a concrete pair of keys.
    int marked[Table::marked ? 9 : 1][Table::marked ? Table::D : 1][Table::marked ? Table::D : 1];
    int low[9], best;
};
} // namespace passes
