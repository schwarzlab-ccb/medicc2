// Fixed-count score bounds for capped, diploid-to-tumour PCAWG profiles.
// Input is one chromosome per line, output is the chromosome followed by
// (lower, upper) event counts for j=0,1,2. Add j ONCE per whole genome.
// Build as a single translation unit just like the library.
#include "../medicc/fstengine/src/fstengine.cpp"
#include <iostream>
#include <unordered_set>

namespace {
constexpr int span = 6;
using Costs = std::array<std::vector<unsigned char>, 3>;

// Lower bounds on consecutive groups of interval boundaries. Project each
// real history onto the window, relax the order of local events, and count
// only the event ends inside the group. Ends at either cut are free. The
// window still undergoes exactly j WGDs. This can only decrease its cost.
Costs window_costs(int n, bool left, bool right) {
    int size = 1;
    for (int i = 0; i < n; ++i) size *= 9;
    struct Edge { int target, price; };
    std::vector<std::vector<Edge>> graph(size);
    std::vector<int> doubled(size);
    for (int src = 0; src < size; ++src) {
        int cn[span], place[span];
        for (int i = 0, q = src, p = 1; i < n; ++i, q /= 9, p *= 9) {
            cn[i] = q % 9;
            place[i] = p;
            doubled[src] += p * std::min(8, 2 * cn[i]);
        }
        for (int a = 0; a < n; ++a) {
            int loss = src, gain = src, segment = src;
            bool allowed = true;
            for (int b = a; b < n; ++b) {
                if (cn[b]) {
                    loss -= place[b];
                    gain += place[b];
                }
                if (cn[b] == 8) allowed = false;
                segment += place[b] * std::min(cn[b], 8-cn[b]);
                int price = (left || a > 0) + (right || b < n-1);
                if (loss != src) graph[src].push_back({loss, price});
                if (allowed && gain != src) graph[src].push_back({gain, price});
                if (segment != src) graph[src].push_back({segment, price});
            }
        }
    }
    Costs dist;
    // Bucketed Dijkstra. 2*8*span bounds the cost of editing each bin
    // separately after all WGDs, including both ends of each interval.
    constexpr int high = 2*8*span+1;
    for (int j = 0; j <= 2; ++j) {
        auto &d = dist[j];
        d.assign(size, high);
        if (!j) d[(size-1)/8] = 0; // 11...1 in base 9
        else for (int i = 0; i < size; ++i)
            d[doubled[i]] = std::min(d[doubled[i]], dist[j-1][i]);
        std::vector<int> queue[high];
        for (int i = 0; i < size; ++i) if (d[i] < high) queue[d[i]].push_back(i);
        for (int price = 0; price < high; ++price)
            for (size_t t = 0; t < queue[price].size(); ++t) {
                int i = queue[price][t];
                if (d[i] != price) continue;
                for (auto e : graph[i]) if (d[e.target] > price + e.price) {
                    d[e.target] = price + e.price;
                    queue[d[e.target]].push_back(e.target);
                }
            }
    }
    return dist;
}

Costs tables[span+1][2][2];

// Maximize over partitions of boundaries (not bins). Adjacent windows
// share a bin, but never charge the same interval endpoint twice.
std::vector<int> suffix_costs(const std::string &y, int j, const BoundTables &bounds) {
    int n = int(y.size());
    auto suffix = directed_boundaries(std::string(n, '1'), y, j, bounds);
    suffix.push_back(0);
    for (int i = n; i >= 0; --i) {
        suffix[i] += suffix[i+1];
        int start = std::max(i-1, 0), word = 0, place = 1;
        for (int b = start; b < n && b-start < span; ++b) {
            word += place * (y[b]-'0');
            place *= 9;
            for (int end = std::max(i+1, b+1); end <= b+1+(b == n-1); ++end) {
                auto &d = tables[b-start+1][i == 0][end > n][j];
                suffix[i] = std::max(suffix[i], d[word] + suffix[end]);
            }
        }
    }
    return suffix;
}

// Cost of still-unseen boundaries [left, end). We may know the exact
// shortfall at both ends after scanning the two partial histories.
struct Gaps {
    std::vector<std::vector<int>> cost;
    Gaps(const std::string &word, int j, const BoundTables &bounds) {
        int n = int(word.size());
        auto edges = directed_boundaries(std::string(n, '1'), word, j, bounds);
        cost.assign(n+2, std::vector<int>(n+2));
        for (int i = n; i >= 0; --i) {
            for (int end = i+1; end <= n+1; ++end) {
                int &best = cost[i][end];
                best = edges[i] + cost[i+1][end];
                int start = std::max(i-1, 0), id = 0, place = 1;
                for (int b = start; b < n && b < end && b-start < span; ++b) {
                    id += place*(word[b]-'0');
                    place *= 9;
                    for (int t = std::max(i+1, b+1); t <= std::min(end,b+1+(b == n-1)); ++t) {
                        auto &d = tables[b-start+1][i == 0][t > n][j];
                        best = std::max(best, d[id]+cost[t][end]);
                    }
                }
            }
        }
    }
};

struct Hash {
    size_t operator()(const passes::Key &k) const {
        return (k[0]*741103597ULL + k[1])*19234301ULL + k[2];
    }
};

// A unit change in a valid unary key flips the last one or first
// zero of one stage. Check such neighbors by hash rather than scanning
// a large layer when only one boundary remains.
using KeySet = std::unordered_set<passes::Key, Hash>;
bool adjacent(const KeySet &keys, passes::Key q, int j) {
    for (int h = 0; h < passes::stages*(j+1); ++h) {
        int depth = passes::active(q,h), stage = h % passes::stages;
        int pos = passes::shift[stage] + depth;
        auto &cell = q[h / passes::stages];
        for (int bit = pos-(depth > 0); bit < pos+(depth < passes::bits[stage]); ++bit) {
            cell ^= uint64_t(1) << bit;
            if (keys.count(q)) return true;
            cell ^= uint64_t(1) << bit;
        }
    }
    return false;
}

// For a fixed cost budget, grow towards the middle from whichever
// side has fewer live states. A cut costs the absolute differences in
// open interval counts. Through zeroes, changes may be deferred to the
// next positive bin. D never needs to be reopened at a cut.
int meet(const passes::Primitives &parts, const std::string &word, int j,
         int limit, const Gaps &gap, long long &work) {
    using namespace passes;
    Layer sides[2] = {{{{}, 0, -1}}, {{{}, 0, -1}}}, next;
    std::vector<Bin> bins;
    KeySet seen, previous, opposite;
    // A larger frontier is reserved for the optional, low-concurrency
    // refinement of the few remaining one-WGD chromosomes.
    const size_t max_layer = work >= 1000000000LL ? 750000 : 120000;
    int a = 0, b = int(word.size());
    while (a < b) {
        bool back = sides[0].size() > sides[1].size();
        Layer &before = sides[back], &other = sides[!back];
        int target = word[back ? --b : a++] - '0';
        int room = 2*limit - other.front().cost - gap.cost[a][b+1];
        // At the last bin, the cut itself is checked explicitly below.
        if (room < before.front().cost) return INF;
        if ((work -= int(before.size())*(j+1)) < 0) return -1;
        bins.resize(before.size());
        int least = INF;
        for (size_t r = 0; r < before.size(); ++r) {
            bins[r].prepare(parts,before[r].key,j,target,false);
            least = std::min(least, before[r].cost+bins[r].tail[0][1]);
        }
        next.clear();
        seen.clear();
        if (a == b) {
            for (auto &u : other)
                if (u.cost == other.front().cost) opposite.insert(u.key);
        }
        size_t older = 0;
        for (int d = least; d <= room; ++d) {
            size_t cheaper = next.size();
            bool use_hash = cheaper-older > 256;
            previous.clear();
            if (use_hash)
                for (size_t t = older; t < cheaper; ++t) previous.insert(next[t].key);
            for (size_t r = 0; r < before.size() && before[r].cost <= d; ++r) {
                int delta = d-before[r].cost;
                if (delta < bins[r].tail[0][1]) continue;
                bool success = bins[r].each(1,delta,[&](const Key &key) {
                    if (--work < 0) return true;
                    if (!seen.insert(key).second) return false;
                    if (seen.size() > 4*max_layer) { work = -1; return true; }
                    if (a == b) {
                        if (other.front().cost + d + 1 == 2*limit && opposite.size() > 256) {
                            if (opposite.count(key) || adjacent(opposite,key,j)) return true;
                            // Other paths may cost one more and match exactly.
                            for (size_t t = opposite.size(); t < other.size(); ++t) {
                                if (other[t].cost + d > 2*limit) break;
                                if (other[t].key == key) return true;
                            }
                            return false;
                        }
                        for (const auto &u : other) {
                            if (u.cost + d > 2*limit) break;
                            if (u.cost + d + distance(u.key,key) <= 2*limit) return true;
                        }
                        work -= int(other.size())/16;
                        return work < 0;
                    }
                    size_t scan = use_hash ? older : cheaper;
                    work -= int(scan)/16;
                    if (work < 0 || next.size() >= max_layer) {
                        work = -1;
                        return true;
                    }
                    if (use_hash && adjacent(previous,key,j)) return false;
                    for (size_t q = 0; q < scan; ++q)
                        if (next[q].cost + distance(next[q].key,key) <= d) return false;
                    next.push_back({key,d,-1});
                    return false;
                });
                if (success) return work < 0 ? -1 : limit;
            }
            older = cheaper;
        }
        if (next.empty()) return INF;
        before.swap(next);
    }
    return INF;
}

// Restrict the prefix to one L,G block and j consecutive WGDs. Sweep
// stages instead of whole bins and prune by prefix cost and open count.
// Every surviving complete path is feasible, but these are upper bounds.
int staged(const passes::Primitives &parts, const std::string &word, int j, int width) {
    using namespace passes;
    std::vector<Partial> states{{0,1,0,0}}, next;
    for (char c : word) {
        for (auto &u : states) u.cn = 1;
        for (int h = -2; h < stages; ++h) {
            int op = h < 0 ? h+2 : h%3;
            int pos = h < 0 ? 48+8*op : shift[h];
            uint64_t mask = ((uint64_t(1) << bits[op]) - 1) << pos;
            next.clear();
            for (const auto &u : states) {
                int old = count(u.key & mask);
                for (const auto &t : parts.table[op][old][u.cn]) {
                    if (h == stages-1 && t.value != c-'0') continue;
                    if (h == -1 && t.value > 4) continue;
                    if (!t.value && c != '0') continue;
                    uint64_t field = ((uint64_t(1) << t.depth)-1) << pos;
                    int v = h == -1 ? std::min(8,t.value << j) : t.value;
                    next.push_back({(u.key & ~mask) | field, v,
                                    u.cost+std::max(0,t.depth-old), u.depth+t.depth-old});
                }
            }
            if (next.empty()) return INF;
            reduce(next);
            int keep = h == stages-1 ? width : 2*width;
            if (int(next.size()) > keep) {
                std::nth_element(next.begin(), next.begin()+keep, next.end(),
                    [](const Partial &a, const Partial &b) {
                        return 3*(a.cost-b.cost) < a.depth-b.depth;
                    });
                next.resize(keep);
            }
            states.swap(next);
        }
    }
    int best = INF;
    for (auto &s : states) best = std::min(best,s.cost);
    return best;
}

using Scores = std::array<int, 6>;
Scores score_word(const Model &m, const std::string &y, long long quota) {
    const auto &parts = *m.passes;
    const auto bounds = bound_tables(m, true);
    std::string x(y.size(), '1'), rev(y.rbegin(), y.rend());
    Scores out;
    for (int j = 0; j <= 2; ++j) {
        auto suffix = suffix_costs(y, j, bounds);
        auto reverse = suffix_costs(rev, j, bounds);
        int lo = (std::max(suffix[0], reverse[0])+1)/2;
        int hi = int(upper_bound_doubled(x, j, y, true));
        // Both directions have the same optimum. Closing all events at
        // chromosome ends makes reversal preserve every interval cost.
        auto improve = [&](const std::string &src, const std::string &dst, int k,
                           const std::vector<int> &rest, int width) {
            if (hi > lo)
                hi = std::min(hi, passes::directed_run(parts, src, dst, k, hi-1, rest, width, nullptr));
        };
        improve(x, y, j, suffix, 16);
        improve(x, rev, j, reverse, 16);
        if (j && hi > lo) {
            // A history with all WGDs at the beginning is feasible.
            auto initial = doubled(x,j);
            improve(initial, y, 0, suffix, 24);
            improve(initial, rev, 0, reverse, 24);
        }
        long long work = quota;
        for (; lo < hi; ++lo) {
            int v = passes::directed_run(parts, x, y, j, lo, suffix, 0, nullptr, &work);
            if (v < 0) break; // stopped for work, no inference at this budget
            if (v != INF) { hi = v; break; }
        }
        if (!j && lo < hi) {
            hi = std::min(hi, passes::single_block(parts, x, y, hi-1, suffix));
            lo = hi;
        }
        if (j && lo < hi) {
            improve(x, y, j, suffix, 96);
            improve(x, rev, j, reverse, 96);
        }
        if (j && lo < hi) {
            for (int width : {10,36,72,192}) {
                hi = std::min(hi, staged(parts, y, j, width));
                hi = std::min(hi, staged(parts, rev, j, width));
                if (lo == hi || (width >= 36 && quota <= 1000000)) break;
            }
        }
        if (j && lo < hi && (quota > 1000000 || y.size() <= 20)) {
            Gaps gap(y,j,bounds);
            work = quota;
            while (lo < hi) {
                int v = meet(parts,y,j,lo,gap,work);
                if (v < 0) break;
                if (v != INF) { hi = v; break; }
                ++lo;
            }
        }
        if (lo > hi) throw std::logic_error("Inconsistent bounds");
        out[2*j] = lo;
        out[2*j+1] = hi;
    }
    return out;
}
} // namespace

int main(int argc, char **argv) {
    if (argc != 3 && !(argc == 4 && std::string(argv[3]) == "--refine-one")) {
        std::cerr << "usage: score_passes ancestral_parts.txt work_per_count [--refine-one]\n";
        return 2;
    }
    auto model = load_model(argv[1], true, true);
    long long quota = std::stoll(argv[2]);
    std::vector<std::string> input;
    std::vector<Scores> out;
    for (std::string y; std::cin >> y;) {
        if (y.find_first_not_of("012345678") != std::string::npos) return 2;
        input.push_back(y);
        out.emplace_back();
        if (argc == 4)
            for (auto &v : out.back()) if (!(std::cin >> v)) return 2;
    }
    for (int n = 1; n <= span; ++n)
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b)
                tables[n][a][b] = window_costs(n, a, b);
    // Workers share only immutable tables, never the engine caches.
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < int(input.size()); ++i) {
        if (argc == 3) {
            out[i] = score_word(model, input[i], quota);
            continue;
        }
        auto y = input[i];
        int &lo = out[i][2], &hi = out[i][3];
        for (int dir = 0; dir < 2 && lo < hi; ++dir) {
            std::reverse(y.begin(),y.end());
            for (int width : {96, 320, 512})
                hi = std::min(hi, staged(*model.passes, y, 1, width));
            Gaps gap(y,1,bound_tables(model,true));
            long long work = quota;
            while (lo < hi) {
                int v = meet(*model.passes,y,1,lo,gap,work);
                if (v < 0) break;
                if (v == INF) ++lo;
                else hi = lo;
            }
        }
    }
    for (size_t i = 0; i < input.size(); ++i) {
        std::cout << input[i];
        for (int a : out[i]) std::cout << '\t' << a;
        std::cout << '\n';
    }
}
