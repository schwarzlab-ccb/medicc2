// Step through ONE pair distance K(x, y) in the debugger (local helper, not a test).
// Build: make debug_27_score     Run from the repository root (it reads medicc/objects/ancestral_parts.txt).
// Other strings: build/debug/debug_27_score 224X242 212X203
//
// Before the real call, it prints what score() will see, so you know what to expect at each breakpoint:
// the chromosome pieces, and per WGD choice (branch = 3k + j) the lower / upper bound of each piece.
// A piece with lower == upper is settled by the bounds alone; only the others reach fixed() and A*.
#include <iomanip>
#include <iostream>
#include "medicc/fstengine/src/fstengine.cpp"

// The same chromosome split as score() (scoring.hpp:55-66): cut at X, drop columns equal to the previous one
static std::vector<std::pair<std::string, std::string>> pieces(const std::string &x, const std::string &y) {
    std::vector<std::pair<std::string, std::string>> out(1);
    for (size_t i = 0; i < x.size(); ++i) {
        if (x[i] == 'X') {
            out.emplace_back();
            continue;
        }
        auto &s = out.back();
        if (s.first.empty() || s.first.back() != x[i] || s.second.back() != y[i]) {
            s.first += x[i];
            s.second += y[i];
        }
    }
    return out;
}

int main(int argc, char **argv) {
    std::string x = argc > 2 ? argv[1] : "224X242";
    std::string y = argc > 2 ? argv[2] : "212X203";

    void *handle = fstengine_load("medicc/objects/ancestral_parts.txt", 0);
    if (!handle) {
        std::cerr << "load failed: " << am_error() << " (run from the repository root)\n";
        return 1;
    }
    Model &m = *static_cast<Model *>(handle);

    std::cout << "x = " << x << "\ny = " << y << "\n\n";
    auto chromosomes = pieces(x, y);
    for (auto &[a, b] : chromosomes) {
        std::cout << "piece " << a << " / " << b << "   branch: lower..upper  (* = needs a search)\n";
        for (int k = 0; k <= 2; ++k) {
            std::cout << "   ";
            for (int j = 0; j <= 2; ++j) {
                int branch = 3 * k + j;
                double lower = lower_bound_with_wgd(a, b, branch), upper = upper_bound_with_wgd(a, b, k, j, false);
                std::cout << " k" << k << "j" << j << ": " << std::setw(2) << lower << ".." << std::setw(2) << upper
                          << (lower == upper ? "  " : " *");
            }
            std::cout << "\n";
        }
    }
    std::cout << "\n(each WGD costs 1 on top: branch total = k + j + sum of the pieces)\n\n";

    // ---- the real thing: put a breakpoint here and Step Into ----
    double distance = score(m, x, y, false);

    std::cout << "K(x, y) = " << distance << "\n";
    std::cout << "exact chromosome scores now cached: " << m.chromosome_scores.size() << "\n";
    for (auto &[key, value] : m.chromosome_scores)
        std::cout << "   " << key << " = " << value << "\n";
    am_free(handle);
}
