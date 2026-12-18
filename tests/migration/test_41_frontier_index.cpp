// Run with ./test_fstengine.sh 41. Compare the indexed boundary test to a
// full scan, including partial words, the scan cutoffs and reused indexes.
#include <cassert>
#include <random>
#include "medicc/fstengine/src/pass_pair.hpp"

using namespace passes;

int main() {
    std::mt19937 rng(410155);
    auto random_state = [&](int depth) {
        PairState q{};
        q.depth = depth;
        while (depth) {
            auto &arm = rng() % 2 ? q.a : q.b;
            int h = rng() % (3 * stages);
            int d = active(arm, h);
            if (d == bits[h % stages]) continue;
            arm[h / stages] |= 1ULL << (shift[h % stages] + d);
            --depth;
        }
        // Every closed interval contributes two additional boundaries.
        q.cost = q.depth + 2 * (rng() % 8);
        return q;
    };

    FrontierIndex index;
    for (int n : {0, 1, 96, 95, 97, 127, 128, 129, 513, 2048}) {
        for (int mode = 0; mode < 3; ++mode) {
            Frontier states;
            for (int i = 0; i < n; ++i) {
                auto q = random_state(mode == 0 ? 11 : rng() % 24);
                if (mode == 0) q.cost = 15; // one large group
                if (mode == 1) q.cost = q.depth;
                states.push_back(q);
            }
            std::sort(states.begin(), states.end(), [](const auto &a, const auto &b) {
                return a.cost < b.cost;
            });
            index.build(states, n);
            // The caller can append new candidates while querying the cheaper prefix.
            states.push_back(PairState{});
            for (int trial = 0; trial < 400; ++trial) {
                auto q = n && trial % 3 == 0 ? states[rng() % n] : random_state(trial % 20);
                int best = INF;
                for (int i = 0; i < n; ++i) {
                    const auto &v = states[i];
                    best = std::min(best, v.cost + distance(v.a, q.a) + distance(v.b, q.b));
                }
                for (int limit : {best - 2, best - 1, best, best + 1, int(rng() % 50)})
                    assert(index.fits(q, limit, states, n) == (n && best <= limit));
            }
        }
    }
}
