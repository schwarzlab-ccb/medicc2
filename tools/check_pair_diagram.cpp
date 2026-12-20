// Stress the bounded decision-diagram memo, including a miss when every
// cache slot is occupied. Run with a timeout (see segmental_passes.md).
#include "../medicc/fstengine/src/fstengine.cpp"
#include <random>
#include <iostream>

// A nondeterministic first label reaches two live states and a dead
// branch. Reuse one transition table twice, retaining both positions at
// which the parent may change its label. Only optimal finals contribute.
static bool check_trace() {
    using namespace passes;
    std::vector<TraceLayer> trace(5);
    auto save = [&](int i, const std::vector<std::vector<std::pair<int, int>>> &edges) {
        Entries nodes(edges.size());
        for (size_t q = 0; q < edges.size(); ++q) nodes[q].incoming = edges[q];
        trace[i].save(nodes);
    };
    save(0, {{}});
    save(1, {{{0, 3}}, {{0, 3}}, {{0, 3}}});
    save(3, {{{0, 2}}, {{0, 4}, {1, 3}}, {{2, 6}}});
    save(4, {{{0, 1}, {1, 2}}, {{2, 7}}});
    auto f = trace_subsets(trace, {0, 1, 3, 3, 4}, {0, -1});
    if (f.Start() < 0 || !(f.Properties(fst::kIDeterministic, true) & fst::kIDeterministic))
        return false;
    std::vector<int> words;
    auto visit = [&](auto &self, int q, int prefix) -> void {
        if (f.Final(q) == W::One()) words.push_back(prefix);
        for (fst::ArcIterator<Vec> it(f, q); !it.Done(); it.Next())
            self(self, it.Value().nextstate, 10 * prefix + it.Value().ilabel);
    };
    visit(visit, f.Start(), 0);
    return words == std::vector<int>{3221, 3242, 3332, 3432};
}

static int check_cache() {
    using namespace passes::diagram;
    Memo memo;
    Link hit;
    constexpr int n = 1 << 18;
    std::vector<bool> filled(n);
    int left = n;
    for (int i = 0; i < n; ++i) memo.put(i, {i, i % 61});
    for (int i = n; left && i < 20000000; ++i) {
        auto slot = mix(i + 1) & (n - 1);
        if (!filled[slot]) {
            --left;
            filled[slot] = true;
        }
        memo.put(i, {i, i % 61});
        if (!memo.get(i, hit) || hit.id != i || hit.cost != i % 61) return 1;
    }
    if (left || memo.get(30000000, hit)) return 1;
    for (int i = 0; i < 5000000; ++i)
        if (memo.get(i, hit) && (hit.id != i || hit.cost != i % 61)) return 1;
    memo.clear();
    if (memo.get(0, hit)) return 1;
    memo.put(0, {5, 37});
    if (!memo.get(0, hit) || hit.id != 5 || hit.cost != 37) return 1;
    return 0;
}

// Distinguish the four early trials and a case that really needs ASASA.
// Check the final block explicitly: there is no WGD in these examples.
static bool check_trials(const passes::Primitives &parts) {
    using namespace passes;
    using diagram::Trial;
    auto fits = [&](std::string x, std::string y, int budget, Trial trial) {
        auto bound = estimates<DepthTable>(parts, x, y, 0, 0, budget);
        return diagram::feasible(parts, x, y, 0, 0, budget, bound, trial);
    };
    return fits("2", "3", 1, Trial::Units) &&
           !fits("2", "4", 1, Trial::Units) &&
           fits("2", "4", 1, Trial::RightASA) && !fits("2", "4", 1, Trial::LeftASA) &&
           fits("4", "2", 1, Trial::LeftASA) && !fits("4", "2", 1, Trial::RightASA) &&
           fits("24", "42", 2, Trial::BothASA) && !fits("24", "42", 2, Trial::RightASA) &&
           !fits("2", "8", 2, Trial::BothASA) && fits("2", "8", 2, Trial::Full);
}

// Compare the dense right-arm update with a scalar minimum over
// all reachable next labels in the original boundary direction.
static bool check_dense_bounds(const passes::Primitives &parts) {
    using namespace passes;
    constexpr int d = PlateauTable::D, k = 1, j = 2;
    const auto &t = depth_table<PlateauTable>(parts);
    Message l{linear("37"), 0, 2}, r{linear("85"), 0, 2};
    MessageBounds b(parts, column_masks(l), column_masks(r), k, j, false,
                    RunLayers(l), RunLayers(r), MessageBounds::Projection::Saturation);
    std::vector<MessageBounds::Label> options;
    for (int z = 0; z < 9; ++z)
        for (int a = 0; a < d; ++a)
            for (int c = 0; c < d; ++c) {
                int da = t.single[k][z][7][a], dc = t.single[j][z][5][c];
                if (da != 255 && dc != 255)
                    options.push_back({z, 7 * d + a, 5 * d + c, da + dc});
            }
    if (options.size() < 96) return false;
    const auto &tail = b.tails.at(b.index.at(0).at(0));
    for (int z = 0; z < 9; ++z)
        for (int a = 0; a < d; ++a)
            for (int c = 0; c < d; ++c) {
                int best = INF;
                if (t.single[k][z][3][a] != 255 && t.single[j][z][8][c] != 255)
                    for (auto q : options)
                        best = std::min(best, q.cost + t.edge[k][z][q.z][3 * d + a][q.x] +
                                               t.edge[j][z][q.z][8 * d + c][q.y]);
                if (best != tail.suffix.at((z * d + a) * d + c)) return false;
            }
    return true;
}

// Exercise the diagram directly, including budgets at which production
// dispatch would return early on a witness. Width zero makes the reference
// enumerate the unrestricted frontier using just the small depth bound.
static bool check_pairs(const passes::Primitives &parts) {
    using namespace passes;
    std::mt19937 rng(249069);
    int matched[2] = {};
    auto check = [&](const std::string &x, const std::string &y, int k, int j, int budget) {
        auto simple = estimates<DepthTable>(parts, x, y, k, j, budget);
        bool expected = pair_feasible(parts, x, y, k, j, budget, 0, simple);
        auto detailed = estimates<LossTable>(parts, x, y, k, j, budget);
        bool actual = diagram::feasible(parts, x, y, k, j, budget, detailed);
        auto plateau = estimates<PlateauTable>(parts, x, y, k, j, budget);
        bool shallow = diagram::feasible(parts, x, y, k, j, budget, simple);
        bool wide = diagram::feasible(parts, x, y, k, j, budget, plateau);
        using diagram::Trial;
        bool witness = diagram::feasible(parts, x, y, k, j, budget, simple, Trial::Units) ||
                       diagram::feasible(parts, x, y, k, j, budget, plateau, Trial::Units);
        for (auto trial : {Trial::Units, Trial::LeftASA, Trial::RightASA, Trial::BothASA,
                           Trial::LastA, Trial::LastASA})
            witness |= diagram::feasible(parts, x, y, k, j, budget, detailed, trial);
        if (actual != expected || shallow != expected || wide != expected || (witness && !expected)) {
            std::cerr << "Mismatch for " << x << " / " << y << ", WGDs " << k << ", " << j
                      << ", budget " << budget << ", expected " << expected << ", loss " << actual
                      << ", depth " << shallow << ", plateau " << wide << ", witness " << witness << '\n';
            return false;
        }
        ++matched[expected];
        return true;
    };
    for (int t = 0; t < 1000; ++t) {
        int n = 1 + rng() % 8, k = rng() % 3, j = rng() % 3;
        std::string x, y;
        for (int i = 0; i < n; ++i) {
            int a = rng() % 9, b = rng() % 9;
            if (t % 2) {
                // Bias half the pairs towards a cheap feasible history.
                int parent = 1 + rng() % 2;
                if (rng() % 5) a = parent << k;
                if (rng() % 5) b = parent << j;
            }
            if (t % 5 == 1) a = 0;
            if (t % 5 == 2) b = 0;
            if (!a && !b) continue;
            x += '0' + a;
            y += '0' + b;
        }
        if (x.empty()) continue;
        if (!check(x, y, k, j, rng() % 5)) return false;
        // Retain every original case. Sample higher budgets separately,
        // as the unrestricted reference can be expensive at six events.
        if (t % 8 == 0 && !check(x, y, k, j, 5 + (t / 8) % 2)) return false;
    }
    std::cout << matched[1] << " feasible and " << matched[0] << " infeasible checks passed.\n";
    return matched[0] && matched[1];
}

int main() {
    if (!check_trace()) {
        std::cerr << "Shared-layer traceback check failed.\n";
        return 1;
    }
    if (check_cache()) {
        std::cerr << "Memo cache check failed.\n";
        return 1;
    }
    std::cout << "Cache collisions, full-table miss and reuse passed.\n";
    for (bool cap : {true, false}) {
        auto m = load_model("medicc/objects/ancestral_parts.txt", cap, true);
        std::cout << (cap ? "Capped " : "Uncapped ") << std::flush;
        if (!check_dense_bounds(*m.passes)) {
            std::cerr << "Dense boundary check failed.\n";
            return 1;
        }
        if (!check_trials(*m.passes)) {
            std::cerr << "Restricted pass check failed.\n";
            return 1;
        }
        if (!check_pairs(*m.passes)) return 1;
    }
}
