#pragma once

// Shared types of the fstengine (copy-number engine). A Message is a fixed-length
// weighted acceptor over the CN alphabet 0..MAX_CN and X;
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
// Copy numbers 0..MAX_CN, one character each: '0'..'9' then 'a'.. (hex, extended: 16 = 'g').
// OpenFST labels: copy number c -> c + 1 (label 0 is epsilon), X -> X_LABEL.
// MAX_CN is fixed when the engine is compiled: setup.py builds one library per value
// (fstengine8.cpp -> _fstengine8, fstengine16.cpp -> _fstengine16; they set FSTENGINE_MAX_CN) and model.py loads the one that
// ModelConfig.max_cn asks for. Each value has its own model file (objects/ancestral_parts*.txt)
// and bound tables (chromosome_constants_<MAX_CN>.hpp).
#ifndef FSTENGINE_MAX_CN
#define FSTENGINE_MAX_CN 16
#endif
constexpr int MAX_CN = FSTENGINE_MAX_CN;
static_assert(MAX_CN == 8 || MAX_CN == 16, "the engine is built for a maximum copy number of 8 or 16");
constexpr int N_CN = MAX_CN + 1;
constexpr int X_LABEL = N_CN + 1;
constexpr char CN_SYMBOLS[] = "0123456789abcdefg"; // the first N_CN are used
static_assert(sizeof(CN_SYMBOLS) >= N_CN + 1, "one symbol per copy number");
// Copy number of a symbol, -1 if it is not one
static inline int cn_of(char c) {
    int cn = c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'g' ? c - 'a' + 10 : -1;
    return cn <= MAX_CN ? cn : -1;
}
static inline char cn_char(int cn) {
    if (cn < 0 || cn > MAX_CN)
        throw std::runtime_error("Copy number out of range");
    return CN_SYMBOLS[cn];
}
struct Message {
    Vec fst;
    double offset = 0;
    int length = 0;
};
namespace chain {
struct Base; // chain_search.hpp
}
// One arc of AD, for chain::search: reads a copy number, writes 'doubled' (even; X for X), costs 'weight'
struct DoublingArc {
    int doubled;
    double weight;
    int next;
};
struct Model {
    Vec a, ad;
    // For chain::search (chain_search.hpp): the arcs of AD per state and input copy number
    // (as label - 1, X = N_CN)
    std::vector<std::array<std::vector<DoublingArc>, N_CN + 1>> ad_arcs;
    // A o word ("A" + word) or A_even o word ("E" + word) of the scores (chain::Base); large, so
    // the scheduler clears it after each row.
    std::unordered_map<std::string, std::shared_ptr<const chain::Base>> suffix_cache;
    // a_even: A with only even input copy numbers (and X). After a WGD every copy number is
    // even (2c), so the A after the last WGD can be a_even.
    Vec a_even;
    Vec loss, gain, doubling;
    int max_wgds = 2;
    // Exact chromosome scores. key = score_key(x, y, k, j, directed) (bounds.hpp). Only finished
    // searches are stored; a search stopped by its cap proves nothing. Bounded by cache_score; kept across rows.
    std::unordered_map<std::string, double> chromosome_scores;
    size_t score_key_bytes = 0; // total length of the keys in chromosome_scores
};
