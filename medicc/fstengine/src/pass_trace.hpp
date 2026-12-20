#pragma once

// A layer of labelled transitions in the minimum-cost ancestor search.
// Only the current frontier needs interval counts, child states and costs.
// Traceback needs the predecessor number and emitted label for each arc.
namespace passes {
struct TraceLayer {
    std::vector<size_t> end;
    std::vector<std::pair<int, int>> arcs;

    template <class Entries> void save(const Entries &entries) {
        size_t count = 0;
        for (const auto &e : entries) count += e.incoming.size();
        arcs.reserve(count);
        end.reserve(entries.size() + 1);
        end.push_back(0);
        for (const auto &e : entries) {
            arcs.insert(arcs.end(), e.incoming.begin(), e.incoming.end());
            end.push_back(arcs.size());
        }
    }

    struct Range {
        using Iter = std::vector<std::pair<int, int>>::const_iterator;
        Iter first, last;
        Iter begin() const { return first; }
        Iter end() const { return last; }
    };
    Range incoming(size_t i) const { return {arcs.begin() + end[i], arcs.begin() + end[i + 1]}; }
    size_t size() const { return end.size() - 1; }
};

// Each set contains the states accepting the same observed parent prefix.
// All arcs emit one non-epsilon label, so no subset can reappear at another
// position. Retain the current and next tables only. Repeated layers still
// consume every original bin, including every possible tied breakpoint.
inline Vec trace_subsets(const std::vector<TraceLayer> &trace, const std::vector<int> &alias,
                         const std::vector<int> &final) {
    using Set = std::vector<int>;
    struct Hash {
        size_t operator()(const Set &v) const {
            size_t h = 0;
            for (int q : v) h = h * 19234301ULL + q + 1;
            return h;
        }
    };
    // Mark states that reach an optimal final. Equal repeated layers
    // can have different sets of live states at different positions.
    std::vector<std::vector<bool>> live(alias.size());
    for (int q : final) live.back().push_back(q >= 0);
    for (int i = int(alias.size()) - 1; i > 0; --i) {
        auto &prev = live[i - 1];
        prev.resize(trace[alias[i - 1]].size());
        const auto &layer = trace[alias[i]];
        for (size_t q = 0; q < layer.size(); ++q)
            if (live[i][q])
                for (auto edge : layer.incoming(q)) prev[edge.first] = true;
    }

    Vec out;
    using Subsets = std::unordered_map<Set, int, Hash>;
    Subsets current;
    out.SetStart(out.AddState());
    current.emplace(Set{0}, out.Start());
    std::vector<std::vector<std::pair<int, int>>> outgoing;
    std::array<Set, 10> by_label;
    for (size_t i = 1; i < alias.size(); ++i) {
        const auto &layer = trace[alias[i]];
        outgoing.resize(live[i - 1].size());
        for (auto &row : outgoing) row.clear();
        for (size_t q = 0; q < layer.size(); ++q)
            if (live[i][q])
                for (auto [p, label] : layer.incoming(q))
                    outgoing[p].emplace_back(label, int(q));
        Subsets next;
        size_t volume = 0;
        for (const auto &[subset, id] : current) {
            for (int p : subset)
                for (auto [label, q] : outgoing[p]) by_label[label - 1].push_back(q);
            for (int label = 1; label <= 10; ++label) {
                auto &v = by_label[label - 1];
                if (v.empty()) continue;
                std::sort(v.begin(), v.end());
                v.erase(std::unique(v.begin(), v.end()), v.end());
                auto [it, fresh] = next.try_emplace(v, -1);
                if (fresh) {
                    // A very wide subset construction is better left to
                    // the original suffix-merging traceback below.
                    volume += v.size();
                    if (volume > 2000000 || next.size() > 65536) return {};
                    it->second = out.AddState();
                }
                out.AddArc(id, Arc(label, label, W::One(), it->second));
                v.clear();
            }
        }
        current.swap(next);
    }
    for (const auto &entry : current) out.SetFinal(entry.second, W::One());
    return out;
}
} // namespace passes
