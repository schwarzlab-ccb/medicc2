#pragma once

// Shared types of the fstengine (copy-number engine). A Message is a fixed-length
// weighted acceptor over the CN alphabet 0..8 and X;
// its integer offset carries cost that was pushed out of the acceptor. The
// Model holds the model primitives (A = L_LOH o G, AD = A o D with the capped
// doubling D) read from objects/ancestral_parts.txt, and per-handle caches.
// A Model is never shared by threads.
#include <fst/fstlib.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using W = fst::TropicalWeightTpl<double>;
using Arc = fst::ArcTpl<W>;
using Fst = fst::Fst<Arc>;
using Vec = fst::VectorFst<Arc>;
using Ptr = std::unique_ptr<Fst>;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr int INF = 100000000;
struct Message {
    Vec fst;
    double offset = 0;
    int length = 0;
};
struct SuffixData; // pair_filter.hpp
namespace passes { struct Primitives; }
struct ChromosomeBounds {
    std::array<double, 9> lower{}, upper{};
};
struct Model {
    bool x2_gain = false;
    std::shared_ptr<const passes::Primitives> passes;
    Vec a, ad;
    // AD with the uncapped doubling (only 0..4 doubled; 5..8 cannot pass a WGD), from the
    // AD_UNCAPPED block. With capped_wgd = false it replaces ad when the model is loaded.
    Vec ad_uncapped;
    // a_even: A with only even input copy numbers (and X). After a WGD every copy number is
    // even (2c, capped at 8), so the A after the last WGD can be a_even.
    Vec a_even;
    Vec loss, gain, doubling;
    int max_wgds = 2;
    // true: D(c) = min(2c, 8) (default). false: D(c) = 2c for c <= 4, no WGD over 5..8.
    bool capped_wgd = true;
    // A o (one CN string), with its forward / backward distances, per string ("A"/"E" + string).
    // Built by suffix_data() (pair_filter.hpp); large, so the scheduler clears it after each row.
    std::unordered_map<std::string, std::shared_ptr<const SuffixData>> suffix_cache;
    // Exact chromosome scores. key = score_key(x, y, k, j, directed) (bounds.hpp). Only finished
    // searches are stored; a search stopped by its cap proves nothing. Bounded by cache_score; kept across rows.
    std::unordered_map<std::string, double> chromosome_scores;
    // Short, compressed pairs recur across matrix rows. Keep all WGD
    // alternatives together; these bounds are not necessarily exact.
    std::unordered_map<std::string, ChromosomeBounds> pair_bounds;
    size_t score_key_bytes = 0; // total length of the keys in chromosome_scores
};
