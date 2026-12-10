// chain::search (chain_search.hpp) against plain Dijkstra on the delayed OpenFST graph (make_graph),
// for every WGD choice: pair scores, directed scores, the language of optimal ancestors (join) and
// messages with several words and separators.
// Build from the repository root (CONDA = the environment's prefix):
//   c++ -std=c++17 -O2 -I. -I$CONDA/include -L$CONDA/lib -Wl,-rpath,$CONDA/lib -lfst \
//       tests/migration/test_27_astar.cpp -o test_27 && ./test_27
#include <cassert>
#include <cstdio>
#include <random>
#include "medicc/fstengine/src/fstengine.cpp"

static Message word(const std::string &s) { return {linear(s), 0, int(s.size())}; }
// A message with the two words a and b (same layout)
static Message both(const std::string &a, const std::string &b) {
    Vec f = linear(a);
    fst::Union(&f, linear(b));
    return {canonical(std::move(f)), 0, int(a.size())};
}
static bool same(Vec a, Vec b) {
    fst::Project(&a, fst::ProjectType::INPUT);
    fst::Project(&b, fst::ProjectType::INPUT);
    return fst::Equivalent(canonical(std::move(a)), canonical(std::move(b)));
}

int main() {
    Heuristic h;
    int calls = 0;
    h.evaluate = [&](int s) {++calls; return double(s); };
    assert(h(2) == 2 && h(2) == 2 && calls == 1); // guesses are cached

    void *handle = fstengine_load("medicc/objects/ancestral_parts.txt", 0);
    assert(handle);
    auto &m = *static_cast<Model *>(handle);
    std::mt19937 random(1);
    auto profile = [&](int bins, int high) {
        std::string s;
        for (int i = 0; i < bins; ++i)
            s += cn_char(random() % 4 ? random() % 5 : random() % (high + 1));
        return s;
    };
    int checked = 0;
    for (int round = 0; round < 24; ++round) {
        int bins = 1 + random() % 3, high = round % 3 ? 8 : MAX_CN;
        std::string x = profile(bins, high), y = profile(bins, high), y2 = profile(bins, high);
        if (round % 4 == 0 && bins > 2) // a separator in the middle
            x[1] = y[1] = y2[1] = 'X';
        Message a = word(x), b = word(y), bb = both(y, y2);
        for (int k = 0; k <= 2; ++k)
            for (int j = 0; j <= 2; ++j) {
                auto la = chain::base(m, a, k > 0), rb = chain::base(m, b, j > 0), rbb = chain::base(m, bb, j > 0);
                // Pair score and the optimal ancestors, single words and a two-word message
                for (auto [right, base] : {std::pair{&b, rb}, std::pair{&bb, rbb}}) {
                    auto old = search(*make_graph(m, a, *right, k, j, false), infinity, true);
                    auto now = chain::search(m, la.get(), *base, k, j, nullptr, infinity, true, true);
                    assert(now.supported && now.cost == old.cost);
                    assert(chain::search(m, la.get(), *base, k, j, nullptr, infinity, false, false).cost == old.cost);
                    if (std::isfinite(old.cost)) {
                        assert(same(old.tight, now.tight));
                        // A cap below the answer finds nothing; the answer itself as the cap does
                        assert(!std::isfinite(chain::search(m, la.get(), *base, k, j, nullptr, old.cost - 1, true, false).cost));
                        assert(chain::search(m, la.get(), *base, k, j, nullptr, old.cost, true, false).cost == old.cost);
                    }
                    ++checked;
                }
                if (k)
                    continue;
                // Directed: the parent x is fixed
                for (auto [right, base] : {std::pair{&b, rb}, std::pair{&bb, rbb}}) {
                    auto old = search(*make_graph(m, a, *right, 0, j, true), infinity, true);
                    auto now = chain::search(m, nullptr, *base, 0, j, &x, infinity, false, true);
                    assert(now.cost == old.cost);
                    if (std::isfinite(old.cost)) { // the child found is one of the optimal children
                        auto child = choose(now.tight, true).first;
                        Vec one = linear(child), children = old.tight;
                        fst::Project(&children, fst::ProjectType::OUTPUT);
                        fst::ArcSort(&children, fst::ILabelCompare<Arc>());
                        Vec hit;
                        fst::Compose(one, children, &hit);
                        fst::Connect(&hit);
                        assert(hit.Start() >= 0);
                    }
                    ++checked;
                }
            }
    }
    am_free(handle);
    printf("%d searches agree\n", checked);
}
