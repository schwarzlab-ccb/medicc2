#pragma once
#include "pass_diagram.hpp"
#include "pass_message_bounds.hpp"

namespace passes {
// A reverse decision diagram gives a lower bound conditional on all
// open counts of a forward prefix. Use it only on single-word joins.
// It never supplies the winning profile. Every tied predecessor remains
// available to the ordinary forward traceback.
struct ReverseSuffix {
    struct Cut {
        std::vector<diagram::Layer> states;
        diagram::Link root;
        int left_stages = 0, right_stages = 0;
        bool fits(const Key &a, const Key &b, int room) const {
            if (root.cost > room) return false;
            // Two arms plus at most one extra B block across a WGD.
            int query[3 * stages];
            for (int h = 0; h < left_stages; ++h) query[left_stages - 1 - h] = active(a, h);
            for (int h = 0; h < right_stages; ++h) query[left_stages + h] = active(b, h);
            return states[0].fits(root.id, query, room - root.cost);
        }
    };
    std::vector<Cut> cuts;
    std::vector<int> positions;
    bool rejected = false;
    const Cut *at(int i) const {
        if (positions.empty() || positions[i] < 0) return nullptr;
        return &cuts[positions[i]];
    }
    ReverseSuffix(const Primitives &parts, const std::vector<int> &lm, const std::vector<int> &rm,
                  int k, int j, bool directed, int budget) {
        if (!parts.segmental || k + j > 1 || directed || budget < 6 || budget > 25 || lm.empty()) return;
        const int n = int(lm.size()) - (lm.back() == X_BIT);
        auto single = [](int m) { return m > 0 && m < X_BIT && !(m & (m - 1)); };
        for (int i = 0; i < n; ++i)
            if (!single(lm[i]) || !single(rm[i])) return;
        // Run a second, inexpensive bound on the reverse diagram itself.
        // Its suffix at each distinct observation covers the corresponding
        // prefix of the original words.
        std::string left, right;
        for (int i = n - 1; i >= 0; --i) {
            if (i && lm[i] == lm[i - 1] && rm[i] == rm[i - 1]) continue;
            left += char('0' + __builtin_ctz(lm[i]));
            right += char('0' + __builtin_ctz(rm[i]));
        }
        if (left.size() > 128 || left.empty()) return;
        Message a{linear(left), 0, int(left.size())}, b{linear(right), 0, int(right.size())};
        MessageBounds forward(parts, column_masks(a), column_masks(b), k, j, false, RunLayers(a), RunLayers(b),
                              MessageBounds::Projection::Losses);
        if (forward.index.empty()) return;
        const auto &ops = diagram::maps(parts);
        positions.assign(lm.size(), -1);
        size_t nodes = 0;
        auto create = [&]() -> Cut & {
            auto &c = cuts.emplace_back();
            c.left_stages = (k + 1) * stages;
            c.right_stages = (j + 1) * stages;
            c.states.resize(c.left_stages + c.right_stages + 1);
            for (int h = 0; h < c.left_stages + c.right_stages; ++h) {
                auto &layer = c.states[h];
                bool backwards = h < c.left_stages;
                int stage = backwards ? c.left_stages - 1 - h : h - c.left_stages;
                layer.setup(ops, stage, backwards ? k : j, backwards, false, false, diagram::Trial::Full);
                layer.preserve_losses();
            }
            return c;
        };
        auto &zero = create();
        for (auto &layer : zero.states) layer.zero();
        zero.root = {0, 0};
        // Omit intervening repeated observations in the lower bound
        // only. The metric to the next distinct observation cannot cost
        // more than a walk through the omitted columns.
        for (int i = n - 1; i >= 0; --i) {
            positions[i] = int(cuts.size()) - 1;
            if (i && lm[i] == lm[i - 1] && rm[i] == rm[i - 1]) continue;
            // A partial index is useful too. All unindexed positions
            // retain the standard forward search.
            if (nodes > 3000000 || cuts.size() > 128) return;
            auto &c = create();
            auto &old = cuts[cuts.size() - 2];
            auto &tail = forward.tails[forward.index[cuts.size() - 2][0]];
            int room = 2 * budget - old.root.cost - (i ? tail.best : 0);
            if (room < 0) {
                rejected = true;
                return;
            }
            auto link = c.states[0].advance(old.root.id, lm[i], rm[i], old.states.data(),
                                            room, !i);
            if (i && link.cost != diagram::absent) {
                auto t = std::make_unique<Estimate<LossTable>>();
                // Each tail is one dense [parent][left][right] loss table.
                if (tail.suffix.size() * sizeof(int) != sizeof t->marked) return;
                std::memcpy(t->marked, tail.suffix.data(), sizeof t->marked);
                for (auto &level : c.states) level.prepare_filter();
                int remaining = 2 * budget - old.root.cost - link.cost;
                link = c.states[0].filter(link.id, lm[i], rm[i], *t, remaining).add(link.cost);
            }
            if (link.cost == diagram::absent) {
                rejected = true;
                return;
            }
            c.root = link.add(old.root.cost);
            for (auto &layer : c.states) {
                nodes += layer.size();
                layer.freeze();
            }
        }
    }
};
} // namespace passes
