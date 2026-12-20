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
        bool fits(const Key &a, const Key &b, int room) const {
            if (root.cost > room) return false;
            int query[2 * stages];
            for (int h = 0; h < stages; ++h) {
                query[stages - 1 - h] = active(a, h);
                query[stages + h] = active(b, h);
            }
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
        if (!parts.segmental || k || j || directed || budget < 8 || budget > 18 || lm.empty()) return;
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
            c.states.resize(2 * stages + 1);
            for (int h = 0; h < 2 * stages; ++h) {
                auto &layer = c.states[h];
                int stage = h < stages ? stages - 1 - h : h - stages;
                layer.setup(ops, stage, 0, h < stages, false, false, diagram::Trial::Full);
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
            if (nodes > 600000 || cuts.size() > 128) return;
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
