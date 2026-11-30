// Step through a tiny ancestral reconstruction in the debugger (local helper, not a test).
// Build: make debug_27_reconstruct     Run from the repository root.
//
// Tree (as medicc builds it: the normal sample sits above the root):
//
//        normal
//          |
//          R            R = MRCA of all tumour samples
//         / \
//        I   L3         I = internal node
//       / \
//      L1  L2
//
// It makes the same C calls, in the same order, as medicc/fstengine/scheduler.py::reconstruct:
//   up pass   : I = join(L1, L2), R = join(I, L3)          (messages: ALL optimal profiles + offset)
//   down pass : R = resolve(normal, R), I = resolve(R, I)  (one profile each)
// and prints every message, so you know what to expect at each breakpoint.
#include <iostream>
#include <set>
#include <string>
#include <vector>
#include "medicc/fstengine/src/fstengine.cpp"

// Every word of an acyclic acceptor (a message is small here, so this is cheap)
static std::set<std::string> words(const Vec &f) {
    std::set<std::string> out;
    if (f.Start() < 0)
        return out;
    std::vector<std::pair<int, std::string>> stack{{f.Start(), ""}};
    while (!stack.empty()) {
        auto [s, w] = stack.back();
        stack.pop_back();
        if (f.Final(s) != W::Zero())
            out.insert(w);
        for (fst::ArcIterator<Vec> it(f, s); !it.Done(); it.Next())
            stack.push_back({it.Value().nextstate, w + symbol(it.Value().ilabel)});
    }
    return out;
}

static void show(const char *name, const Message &m) {
    auto all = words(m.fst);
    std::cout << name << ": offset " << m.offset << ", " << m.fst.NumStates() << " states, "
              << all.size() << " optimal profile(s):";
    for (auto &w : all)
        std::cout << " " << w;
    std::cout << "\n";
}

int main(int argc, char **argv) {
    std::string normal = "22X22";
    std::string L1 = argc > 4 ? argv[1] : "21X23";
    std::string L2 = argc > 4 ? argv[2] : "31X22";
    std::string L3 = argc > 4 ? argv[3] : "22X42";
    if (argc > 4) normal = argv[4];

    void *handle = fstengine_load("medicc/objects/ancestral_parts.txt", 0);
    if (!handle) {
        std::cerr << "load failed: " << am_error() << " (run from the repository root)\n";
        return 1;
    }
    Model &m = *static_cast<Model *>(handle);
    std::cout << "normal " << normal << "   L1 " << L1 << "   L2 " << L2 << "   L3 " << L3 << "\n\n";

    // ---- leaves: a message that accepts only the leaf's profile, offset 0 (am_string) ----
    Message l1{linear(L1), 0, int(L1.size())}, l2{linear(L2), 0, int(L2.size())}, l3{linear(L3), 0, int(L3.size())};

    // ---- up pass (bottom-up): join two child messages into the parent's message ----
    Message I = join(m, l1, l2);          // breakpoint here, Step Into
    show("I = join(L1, L2)", I);
    Message R = join(m, I, l3);           // a message joined with a leaf: offsets add up
    show("R = join(I, L3) ", R);

    // ---- down pass (top-down): pick ONE profile per node, given its parent's profile ----
    auto [r_profile, r_cost] = resolve(m, normal, R);     // root against the normal
    std::cout << "\nR = resolve(normal, R): " << r_profile << "   cost " << r_cost
              << "  (= edge normal->R + R's subtree, i.e. the whole tree length)\n";
    auto [i_profile, i_cost] = resolve(m, r_profile, I);  // internal node against its resolved parent
    std::cout << "I = resolve(R, I):      " << i_profile << "   cost " << i_cost
              << "  (= edge R->I + I's subtree)\n";

    // ---- check: the tree length again, edge by edge, with directed scores (as core.update_branch_lengths) ----
    double total = 0;
    std::pair<std::string, std::string> edges[] = {{normal, r_profile}, {r_profile, i_profile}, {r_profile, L3},
                                                   {i_profile, L1}, {i_profile, L2}};
    std::cout << "\nbranch lengths T(parent -> child):\n";
    for (auto &[p, c] : edges) {
        double t = score(m, p, c, true);
        total += t;
        std::cout << "   " << p << " -> " << c << " : " << t << "\n";
    }
    std::cout << "   total " << total << " (should equal resolve(normal, R) cost " << r_cost << ")\n";
    am_free(handle);
}
