// fstengine: the C interface used by medicc/fstengine/model.py (ctypes)
// The model is P = A + ADA + ADADA with A = L_LOH o G and the capped doubling D(c) = min(2c, 8)
// (or, with capped_wgd = false, the uncapped D(c) = 2c defined only for c <= 4);
// each WGD costs 1. With x2_gain, replace each A by B = A S A S A.
// All headers are included here once: one translation unit, one OpenFST build.
// C functions never throw (an exception must not cross into C / Python): on an error they store
// the text in 'error' (thread_local, fst_operations.hpp) and return nullptr or -1; am_error()
// then returns that text.

#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>

#include "types.hpp"
#include "fst_operations.hpp"
#include "astar.hpp"
#include "pair_filter.hpp"
#include "search.hpp"
#include "messages.hpp"
#include "scoring.hpp"
#include "matrix.hpp"
#include "bounds.hpp"
#include "history.hpp"

// Read the model parts file. Blocks: "NAME n start narcs", one line of n final
// weights (INF = not final), then narcs lines "source ilabel olabel weight target".
// File labels are 0..8 and X = 9; the engine adds 1 because label 0 is epsilon in OpenFST.
// Keep A and AD for scoring, and L_LOH and G for event histories.
static Model load_model(const char *path, bool capped_wgd, bool x2_gain) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error(std::string("Cannot open model file ") + path);
    Model m;
    Vec segment;
    m.x2_gain = x2_gain;
    m.capped_wgd = capped_wgd;
    std::string name;
    int n, start, narcs;
    while (in >> name >> n >> start >> narcs) {
        if (n <= 0 || start < 0 || start >= n || narcs < 0)
            throw std::runtime_error("Bad part header: " + name);
        Vec f;
        for (int i = 0; i < n; ++i)
            f.AddState();
        f.SetStart(start);
        // final state weight line
        for (int i = 0, w; i < n; ++i) {
            if (!(in >> w))
                throw std::runtime_error("Bad final weight in " + name);
            if (w < INF)
                f.SetFinal(i, W(w));
        }
        // FST structure lines
        for (int i = 0, s, a, b, w, t; i < narcs; ++i) {
            if (!(in >>s >> a >> b >> w >> t))
                throw std::runtime_error("Bad arc in " + name);
            f.AddArc(s, Arc(a + 1, b + 1, W(w), t));
        }
        fst::ArcSort(&f, fst::ILabelCompare<Arc>());
        if (name == "A")
            m.a = std::move(f);
        else if (name == "AD")
            m.ad = std::move(f);
        else if (name == "AD_UNCAPPED")
            m.ad_uncapped = std::move(f);
        else if (name == "L_LOH")
            m.loss = std::move(f);
        else if (name == "G")
            m.gain = std::move(f);
        else if (name == (capped_wgd ? "S" : "S_UNCAPPED"))
            segment = std::move(f);
    }
    if (m.a.NumStates() == 0 || m.ad.NumStates() == 0)
        throw std::runtime_error("Model file has no A or AD");
    if (m.loss.NumStates() == 0 || m.gain.NumStates() == 0)
        throw std::runtime_error("Model file has no L_LOH or G");
    if (!capped_wgd) {
        if (m.ad_uncapped.NumStates() == 0)
            throw std::runtime_error("Model file has no AD_UNCAPPED (needed for uncapped WGD)");
        m.ad = std::move(m.ad_uncapped);
    }
    m.ad_uncapped = Vec();
    // One state accepts every doubling, including the separator. Capped: c -> min(2c, 8);
    // uncapped: c -> 2c for c <= 4 only (5..8 have no arc, so no WGD over them).
    const int state = m.doubling.AddState();
    m.doubling.SetStart(state);
    m.doubling.SetFinal(state, W::One());
    for (int cn = 0; cn <= (capped_wgd ? 8 : 4); ++cn)
        m.doubling.AddArc(state, Arc(cn + 1, std::min(2 * cn, 8) + 1, W::One(), state));
    m.doubling.AddArc(state, Arc(label('X'), label('X'), W::One(), state));
    // Older model files without segmental primitives retain their
    // original OpenFST implementation. A stock search never executes S.
    if (m.x2_gain || segment.NumStates())
        m.passes = std::make_shared<passes::Primitives>(m.loss, m.gain, segment, m.doubling, x2_gain);
    // a_even: the states of A, but only the arcs that read an even copy number or X
    // (label = CN + 1, X = 10)
    for (int q = 0; q < m.a.NumStates(); ++q)
        m.a_even.AddState();
    m.a_even.SetStart(m.a.Start());
    for (int q = 0; q < m.a.NumStates(); ++q) {
        m.a_even.SetFinal(q, m.a.Final(q));
        for (fst::ArcIterator<Vec> it(m.a, q); !it.Done(); it.Next()) {
            auto a = it.Value();
            if (a.ilabel == 10 || (a.ilabel - 1) % 2 == 0)
                m.a_even.AddArc(q, a);
        }
    }
    return m;
}

extern "C" {
const char *am_error() {
    return error.c_str();
}

// no_wgd disables whole-genome doubling while preserving local events.
// capped_wgd == 0 uses the uncapped doubling (only copy numbers 0..4 can be doubled)
void *fstengine_load_with_passes(const char *path, int no_wgd, int capped_wgd, int x2_gain) {
    try {
        auto m = std::make_unique<Model>(load_model(path, capped_wgd != 0, x2_gain != 0));
        m->max_wgds = no_wgd ? 0 : 2;
        return m.release();
    } catch (const std::exception &e) {
        error = e.what();
        return nullptr;
    }
}
// Preserve the existing C ABI for callers of the stock model.
void *fstengine_load(const char *path, int no_wgd, int capped_wgd = 1) {
    return fstengine_load_with_passes(path, no_wgd, capped_wgd, 0);
}
void am_free(void *m) {
    delete static_cast<Model *>(m);
}

// A message that accepts only 's', at cost 0 (a leaf of the tree)
void *am_string(const char *s) {
    try {
        return new Message{linear(s), 0, int(std::string(s).size())};
    } catch (const std::exception &e) {
        error = e.what();
        return nullptr;
    }
}
void am_drop(void *p) {
    delete static_cast<Message *>(p);
}
double am_offset(void *p) {
    return static_cast<Message *>(p)->offset;
}

void *fstengine_join(void *m, void *l, void *r) {
    try {
        auto &model = *static_cast<Model *>(m);
        return new Message(join(model, *static_cast<Message *>(l), *static_cast<Message *>(r)));
    } catch (const std::exception &e) {
        error = e.what();
        return nullptr;
    }
}

// Returns the best child profile; its cost goes to *cost. The string lives in 'output'
// (thread_local) until the next call on this thread, so Python copies it at once
const char *fstengine_resolve(void *m, const char *parent, void *child, double *cost) {
    try {
        auto &model = *static_cast<Model *>(m);
        auto r = resolve(model, parent, *static_cast<Message *>(child));
        if (!std::isfinite(r.second))
            throw std::runtime_error("No reachable child");
        output = r.first;
        *cost = r.second;
        return output.c_str();
    } catch (const std::exception &e) {
        error = e.what();
        return nullptr;
    }
}

// directed != 0: T(x,y); otherwise k(x,y). inf if impossible, -1 on an error
double fstengine_score(void *m, const char *x, const char *y, int directed) {
    try {
        auto &model = *static_cast<Model *>(m);
        return score(model, x, y, directed != 0);
    } catch (const std::exception &e) {
        error = e.what();
        return -1;
    }
}

// Inputs and results belong to the calling matrix job. A model is
// used by a single worker, while the matrix can be shared by all workers.
void *fstengine_matrix(const char *const *words, size_t count, int capped, size_t *longest) {
    try {
        return new PairMatrix(words, count, capped != 0, longest);
    } catch (const std::exception &e) {
        error = e.what();
        return nullptr;
    }
}

void fstengine_matrix_free(void *matrix) {
    delete static_cast<PairMatrix *>(matrix);
}

int fstengine_matrix_row(void *matrix, void *model, size_t i, size_t start, size_t step, double *out) {
    try {
        static_cast<PairMatrix *>(matrix)->row(*static_cast<Model *>(model), i, start, step, out);
        return 0;
    } catch (const std::exception &e) {
        error = e.what();
        return -1;
    }
}

double fstengine_branch_score(void *m, const char *parent, const char *child, int *wgd_count) {
    try {
        return score(*static_cast<Model *>(m), parent, child, true, wgd_count);
    } catch (const std::exception &e) {
        error = e.what();
        return -1;
    }
}

const char *fstengine_history(void *p, const char *x, const char *y) {
    try {
        auto &model = *static_cast<Model *>(p);
        output = history(model, x, y);
        return output.c_str();
    } catch (const std::exception &e) {
        error = e.what();
        return nullptr;
    }
}

const char *fstengine_history_from_score(void *p, const char *x, const char *y, double event_count, int wgd_count) {
    try {
        std::string parent(x), child(y);
        compatible(parent, child);
        output = history_from_score(*static_cast<Model *>(p), parent, child, event_count, wgd_count);
        return output.c_str();
    } catch (const std::exception &e) {
        error = e.what();
        return nullptr;
    }
}

// After a matrix row: drop only the large per-string FSTs (suffix_cache). Keep the bounded exact scores.
// The next row asks for many of the same chromosome pairs.
void fstengine_finish_row(void *m) {
    static_cast<Model *>(m)->suffix_cache.clear();
}

// Release all caches of this handle.
void fstengine_clear(void *m) {
    auto &model = *static_cast<Model *>(m);
    model.chromosome_scores.clear();
    model.pair_bounds.clear();
    model.suffix_cache.clear();
    model.score_key_bytes = 0;
}
}
