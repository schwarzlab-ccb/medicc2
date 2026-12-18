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
template <int Buckets, bool Saturation> struct DepthProjection {
    static constexpr int levels = Buckets;
    static constexpr bool marked = Saturation;
    static constexpr int D = levels * (marked ? 2 : 1), N = 9 * D;

    // The wider projection also remembers whether D or a subsequent S
    // reached the cap during the final block. A constant positive output
    // opposite a varying child can arise from just such a plateau. Keeping
    // this bit prevents two neighbouring cuts from assuming incompatible
    // saturation histories at the same depth.
    static int advance(int h, int state, int depth, int input, int output) {
        int d = std::min(levels - 1, state % levels + depth);
        if constexpr (marked) {
            bool hit = state >= levels;
            if (h && h % stages == 0) hit = input == 8;
            if (h % stages % 3 == 2 && depth && output == 8) hit = true;
            if (hit) d += levels;
        }
        return d;
    }
    using Matrix = unsigned char[N][N];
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
        std::memset(single, 255, sizeof single);
        for (int a = 0; a < 9; ++a)
            for (int b = a; b < 9; ++b) {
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
                                    auto &dst = next[r * D + advance(h, u % D, l, x, r)]
                                                    [s * D + advance(h, v % D, t, y, s)];
                                    dst = std::min<int>(dst, cost + std::abs(l - t));
                                }
                        }
                    if ((h + 1) % stages == 0) {
                        int j = h / stages;
                        std::memcpy(edge[j][a][b], next, sizeof next);
                        // All cut costs use absolute differences. Reversing
                        // the bins transposes the matrix.
                        if (a != b) {
                            for (int u = 0; u < N; ++u)
                                for (int v = 0; v < N; ++v)
                                    edge[j][b][a][v][u] = next[u][v];
                        } else
                            for (int u = 0; u < N; ++u)
                                if (!next[u][u]) single[j][a][u / D][u % D] = u % levels;
                    }
                }
            }
    }
};

using DepthTable = DepthProjection<7, false>;
using PlateauTable = DepthProjection<11, true>;

template <class Table = DepthTable> inline const Table &depth_table(const Primitives &p) {
    if (p.doubled[8] < 0) {
        static const Table uncapped(p);
        return uncapped;
    }
    static const Table capped(p);
    return capped;
}
} // namespace passes
