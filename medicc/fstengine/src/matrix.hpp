#pragma once

#include "scoring.hpp"

// Immutable runs shared for the lifetime of a single x2 distance matrix.
// A run ends just before the next change. Consecutive Xs remain separate.
struct PairMatrix {
    struct Run { size_t end; char value; };
    std::vector<std::vector<Run>> profiles;
    PairScores shared;
    bool capped;

    PairMatrix(const char *const *words, size_t count, bool cap, size_t *longest)
        : profiles(count), capped(cap) {
        if (!count) return;
        std::string first(words[0]);
        for (size_t i = 0; i < count; ++i) {
            std::string word(words[i]);
            compatible(first, word);
            size_t length = 0;
            longest[i] = 0;
            for (size_t end = 1; end <= word.size(); ++end) {
                char c = word[end - 1];
                if (end < word.size() && c != 'X' && c == word[end]) continue;
                profiles[i].push_back({end, c});
                length = c == 'X' ? 0 : length + 1;
                longest[i] = std::max(longest[i], length);
            }
        }
    }

    void row(Model &m, size_t i, size_t start, size_t step, double *out) {
        if (!m.x2_gain || m.capped_wgd != capped || i >= profiles.size() || start <= i || !step)
            throw std::runtime_error("Invalid pair matrix job");
        const auto &x = profiles[i];
        for (size_t j = start; j < profiles.size(); j += step) {
            const auto &y = profiles[j];
            Chromosomes parts(1);
            // Merge the two sets of change positions in genomic order.
            size_t a = 0, b = 0;
            while (a < x.size()) {
                const auto &l = x[a], &r = y[b];
                append_column(parts, l.value, r.value, true);
                if (l.end <= r.end) ++a;
                if (r.end <= l.end) ++b;
            }
            *out++ = score_chromosomes(m, parts, false, nullptr, &shared);
        }
    }
};
