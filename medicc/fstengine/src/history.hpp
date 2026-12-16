#pragma once

// Recover one minimum-cost event history per chromosome through loss, gain,
// and k repetitions of (doubling, loss, gain). Each WGD is charged once per branch.
//
// A trace owns one dictionary. Every non-epsilon output label names the successive
// CNs for one bin. Start with the one-character labels already used by linear(y).
static fst::SymbolTable history_symbols() {
    fst::SymbolTable symbols("bin histories");
    symbols.AddSymbol("<eps>", 0);
    for (int id = 1; id <= 10; ++id)
        symbols.AddSymbol(std::string(1, symbol(id)), id);
    return symbols;
}

struct PrependInput : fst::IdentityArcMapper<Arc> {
    explicit PrependInput(fst::SymbolTable &symbols) : symbols(symbols) {}

    Arc operator()(Arc arc) const {
        if (arc.nextstate == fst::kNoStateId)
            return arc; // ArcMap also calls the mapper on a synthetic final weight.
        auto tail = symbols.Find(arc.olabel);
        if (tail.empty() || !arc.olabel)
            throw std::runtime_error("Missing synchronous history output");
        auto id = symbols.AddSymbol(symbol(arc.ilabel) + tail);
        if (id < 0 || id > std::numeric_limits<Arc::Label>::max())
            throw std::runtime_error("Too many distinct bin histories");
        arc.olabel = static_cast<Arc::Label>(id);
        return arc;
    }
    fst::MapSymbolsAction OutputSymbolsAction() const {return fst::MAP_CLEAR_SYMBOLS;}
    uint64_t Properties(uint64_t props) const {return props & fst::kOLabelInvariantProperties; }

    fst::SymbolTable &symbols;
};

static Ptr compose_history(const Fst &left, const Fst &right, fst::SymbolTable &symbols) {
    fst::ArcMapFst<Arc, Arc, PrependInput> annotated(right, PrependInput(symbols));
    return compose(left, annotated);
}

struct ChromosomeHistoryPath {
    double cost;
    Vec fst;
};

static ChromosomeHistoryPath chromosome_history_path(const std::string &x, const std::string &y,
                                                      const std::vector<const Vec *> &stages, double cap) {
    if (stages.empty())
        throw std::runtime_error("No history stages");
    auto symbols = history_symbols();
    Ptr graph = std::make_unique<Vec>(linear(y));
    for (auto stage = stages.rbegin(); stage != stages.rend(); ++stage)
        graph = compose_history(**stage, *graph, symbols);
    graph = compose(linear(x), *graph); // Pin x. All stage outputs are already recorded.

    Vec path;
    std::vector<W> distances;
    BoundQueue queue(*graph, distances, cap, false, nullptr);
    fst::ShortestPathOptions<Arc, BoundQueue, fst::AnyArcFilter<Arc>> options(&queue, {});
    fst::ShortestPath(*graph, &path, &distances, options);
    check(path);
    if (!queue.found || path.Start() == fst::kNoStateId)
        throw std::runtime_error("No optimal history within score bound");
    path.SetOutputSymbols(&symbols);
    auto inputs = history_symbols();
    path.SetInputSymbols(&inputs);
    return {queue.best, std::move(path)};
}

// Each selected arc is one bin. Its history supplies one symbol per stage in full.
static void append_chromosome(const Vec &path, const std::string &x, const std::string &y,
                                std::vector<std::string> &full) {
    full.front() += x;
    int state = path.Start();
    size_t column = 0;
    while (path.Final(state) == W::Zero()) {
        fst::ArcIterator<Vec> arcs(path, state);
        if (arcs.Done())
            throw std::runtime_error("Incomplete history path");
        const auto arc = arcs.Value();
        const auto history = path.OutputSymbols()->Find(arc.olabel);
        if (history.size() != full.size() || symbol(arc.ilabel) != x.at(column) ||
            history.back() != y.at(column) || history[full.size() - 2] != y.at(column))
            throw std::runtime_error("History endpoint mismatch");
        for (size_t i = 1; i < full.size(); ++i)
            full[i] += history[i - 1];
        // history.back() is the identity acceptor y repeating the final stage's output.
        ++column;
        state = arc.nextstate;
    }
    if (column != x.size() || column != y.size())
        throw std::runtime_error("History length mismatch");
}
static std::vector<std::string> chromosome_words(const std::string &s) {
    // Python equivalent s.split("X")
    std::vector<std::string> out(1);
    for (char c : s) {
        if (c == 'X')
            out.emplace_back();
        else
            out.back() += c;
    }
    return out;
}
static std::string history_from_score(Model &m, const std::string &x, const std::string &y, double event_count, int wgd_count) {
    if (wgd_count < 0 || wgd_count > m.max_wgds || !std::isfinite(event_count) ||
        event_count < wgd_count || std::floor(event_count) != event_count)
        throw std::runtime_error("Invalid branch score or WGD count");
    if (m.x2_passes) {
        // Trace the same sequence of primitive states as the scorer.
        // Duplicate columns inherit the same history at no additional cost.
        compatible(x, y);
        const int n = (wgd_count + 1) * 9;
        std::vector<std::string> words(n);
        int cost = wgd_count;
        auto xs = chromosome_words(x), ys = chromosome_words(y);
        for (size_t c = 0; c < xs.size(); ++c) {
            if (c)
                for (auto &s : words) s += 'X';
            std::string a, b;
            std::vector<int> index;
            for (size_t i = 0; i < xs[c].size(); ++i) {
                if (a.empty() || a.back() != xs[c][i] || b.back() != ys[c][i]) {
                    a += xs[c][i];
                    b += ys[c][i];
                }
                index.push_back(int(a.size()) - 1);
            }
            std::vector<passes::Key> path;
            double v = passes::directed(m, a, b, wgd_count, event_count - cost, &path);
            if (!std::isfinite(v)) throw std::runtime_error("No ASASA history within score bound");
            cost += int(v);
            for (int i : index) {
                int cn = a[i] - '0';
                words[0] += a[i];
                for (int k = 0; k <= wgd_count; ++k) {
                    if (k) {
                        cn = m.passes->doubled[cn];
                        if (cn < 0) throw std::runtime_error("Invalid WGD in ASASA history");
                        words[k * 9] += char('0' + cn);
                    }
                    for (int h = 0; h < 8; ++h) {
                        int d = passes::active(path[i], k * 8 + h);
                        if (h % 3 == 0) cn = std::max(0, cn - d);
                        else if (h % 3 == 1 && cn) cn += d;
                        else if (h % 3 == 2 && d) cn = std::min(8, cn * 2);
                        words[k * 9 + h + 1] += char('0' + cn);
                    }
                }
                if (cn != b[i] - '0') throw std::runtime_error("ASASA history endpoint mismatch");
            }
        }
        if (cost != event_count) throw std::runtime_error("ASASA history and score disagree");
        const char *names[] = {"loss","gain","gain_x2","loss","gain","gain_x2","loss","gain","wgd"};
        std::string result = std::to_string(cost) + "\n";
        for (int i = 1; i < n; ++i)
            result += std::string(names[(i-1)%9]) + "\t" + words[i-1] + "\t" + words[i] + "\n";
        return result;
    }
    auto xs = chromosome_words(x), ys = chromosome_words(y);
    std::vector<const Vec *> stages{&m.loss, &m.gain};
    for (int k = 0; k < wgd_count; ++k) {
        stages.push_back(&m.doubling);
        stages.push_back(&m.loss);
        stages.push_back(&m.gain);
    }
    std::vector<std::string> full(stages.size() + 1);
    double remaining = event_count - wgd_count;
    for (size_t c = 0; c < xs.size(); ++c) {
        auto path = chromosome_history_path(xs[c], ys[c], stages, remaining);
        remaining -= path.cost;
        if (c)
            for (auto &word : full)
                word += 'X';
        append_chromosome(path.fst, xs[c], ys[c], full);
    }
    if (remaining != 0)
        throw std::runtime_error("History and branch score differ");
    std::string text = std::to_string(int(event_count)) + "\n";
    for (size_t i = 1; i < full.size(); ++i) {
        const char *kind = i % 3 == 1 ? "loss": i % 3 == 2 ? "gain" : "wgd";
        text += std::string(kind) + "\t" + full[i - 1] + "\t" + full[i] + "\n";
    }
    return text;
}
static std::string history(Model &m, const std::string &x, const std::string &y) {
    int wgd_count;
    double event_count = score(m, x, y, true, &wgd_count);
    if (!std::isfinite(event_count))
        throw std::runtime_error("No finite directed history");
    return history_from_score(m, x, y, event_count, wgd_count);
}
