#pragma once
// The exact search behind scores, join and resolve, for one WGD choice and one piece of the genome.
//
//   two sides (K, join):   min over ancestors z of T_k(z, left) + T_j(z, right)
//   one side (T, resolve): T_j(parent, right) for a fixed parent word
//
// One side with k WGDs is the chain  z -AD-> m_1 -AD-> ... m_k -A-> child  (k = 0: z -A-> child);
// the m are the genomes right after each WGD (even copy numbers) and the child is a word of the
// side's message. The last stage, A o message, is built once (Base: small, with the cheapest
// completion of every state). A search state holds, per side, the state of each AD and of the Base;
// an arc reads one column: the ancestor copy number z, one copy number of every m and of each child.
// States are created only when they survive the bound, so nothing above the cap is built.
// (Composing the layers with OpenFST, delayed or not, builds every m of a state it touches,
// which is far too much at MAX_CN = 16.)
//
// Bound. The boundary relaxation of bounds.hpp is tight, but it counts event boundaries of whole
// chromosomes, not arc weights. It is used through the path that reached a state:
//   a path p fixes the first columns of z, of every m and of the children. An A stage costs at least
//   half its boundaries (tables END1[0] / EDGE1[0] of one A), so every completion of p costs at least
//       ceil((boundaries(p) + rest_i(z_i)) / 2),
//   boundaries(p): the boundaries of all A stages over the columns of p; rest_i(z): the fewest
//   boundaries after column i when the ancestor is z there (a backward pass over END1 / EDGE1 of
//   each side, minimal over the m and over the copy numbers the messages allow).
//   All paths into a state s have the same completions, so for any one path p into s
//       remaining(s) >= ceil((boundaries(p) + rest_i(z_i)) / 2) - g(p).
// Each state keeps the path with the largest such value. The bound is admissible but depends on
// the path, so a state is searched again whenever its distance improves.
//
// Limit. A state has many successors (every m of every layer), and most cost more than the answer.
// The search therefore runs with a cost limit that starts at the lower bound of the piece and is
// raised to the cheapest value it had to drop, until an answer is found or the cap is passed. States
// above the limit are never created.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <queue>
#include <string>
#include <unordered_map>
#include <vector>

#include "types.hpp"
#include "fst_operations.hpp"
#include "chromosome_constants.hpp"

namespace chain {
constexpr int X = N_CN;       // the separator, as a copy-number index (label - 1)
constexpr int NONE = 1 << 20; // no history

// Boundaries of one A at a chromosome end: parent copy number u, child v
static int end_a(int u, int v) {
    int value = chromosome_bound::END1[0][u * N_CN + v];
    return value == 255 ? NONE : value;
}
// Boundaries of one A between two columns: parent (up, u), child (vp, v)
static int edge_a(int up, int u, int vp, int v) {
    int value = chromosome_bound::EDGE1[0][((up * N_CN + u) * N_CN + vp) * N_CN + v];
    return value == 255 ? NONE : value;
}

// A o message (A_even o message below a doubling), trimmed: the last stage of a side
struct Base {
    struct Arc {
        int child;
        double weight;
        int next;
    };
    int start = -1, length = 0;
    std::vector<Arc> arcs;        // sorted by state, then by parent copy number
    std::vector<int> offset;      // arcs of (state, parent): offset[state * (N_CN + 2) + parent] up to the next entry
    std::vector<double> final;    // per state; infinity: not final
    std::vector<double> backward; // per state: the cheapest completion
    std::vector<int> masks;       // per column: bit c = a child can have copy number c; bit X = separator
};
static std::shared_ptr<const Base> base(Model &model, const Message &message, bool even) {
    auto out = std::make_shared<Base>();
    out->length = message.length;
    auto ls = layers(message);
    out->masks.assign(message.length, 0);
    for (int d = 0; d < message.length; ++d)
        for (int s : ls.states[d])
            for (fst::ArcIterator<Vec> it(message.fst, s); !it.Done(); it.Next())
                out->masks[d] |= 1 << (it.Value().ilabel - 1);
    Vec graph(*compose(even ? model.a_even : model.a, message.fst));
    fst::Connect(&graph);
    check(graph);
    if (graph.Start() < 0)
        return out;
    // Minimize as an acceptor over (parent, child) pairs: A and the message are deterministic.
    // Fewer states for the search; costs are whole numbers, so the pushed weights are rounded back.
    fst::EncodeMapper<::Arc> encoder(fst::kEncodeLabels, fst::ENCODE);
    fst::Encode(&graph, &encoder);
    fst::Minimize(&graph);
    fst::Decode(&graph, encoder);
    check(graph);
    fst::ArcSort(&graph, fst::ILabelCompare<::Arc>());
    std::vector<W> backward;
    fst::ShortestDistance(graph, &backward, true);
    int n = graph.NumStates();
    out->start = graph.Start();
    out->offset.reserve(size_t(n) * (N_CN + 2) + 1);
    for (int s = 0; s < n; ++s) {
        out->final.push_back(std::round(graph.Final(s).Value()));
        out->backward.push_back(s < int(backward.size()) ? std::round(backward[s].Value()) : infinity);
        fst::ArcIterator<Vec> it(graph, s);
        for (int parent = 0; parent <= N_CN + 1; ++parent) {
            out->offset.push_back(out->arcs.size());
            for (; !it.Done() && it.Value().ilabel - 1 == parent; it.Next())
                out->arcs.push_back({it.Value().olabel - 1, std::round(it.Value().weight.Value()), it.Value().nextstate});
        }
    }
    out->offset.push_back(out->arcs.size());
    return out;
}

// One side: 'wgds' AD layers over a Base
struct Side {
    const Model *model;
    const Base *last_stage;
    int wgds;
    const std::vector<int> &masks; // of the Base

    // One step of the chain for one column
    struct Step {
        int state[3] = {0, 0, 0};       // two AD states (outermost first), the Base state
        signed char hidden[2] = {0, 0}; // the copy number of each m in this column, before its doubling
        signed char child = 0;
        double weight = 0;
        int boundaries = 0;             // of all A stages: from the previous column to this one
    };
    // Every step from the states 'from' that reads ancestor copy number z (or X). With 'bounded',
    // count the boundaries against the previous column of a path: its ancestor pz, hidden copy
    // numbers ph and child pc; 'fresh' = no previous column in this chromosome.
    void steps(const int *from, bool fresh, int pz, const signed char *ph, int pc, int z, bool bounded,
               std::vector<Step> &out) const {
        out.clear();
        if (z == X) {
            Step step;
            step.child = X;
            for (int i = 0; i < wgds; ++i) {
                const auto &arcs = model->ad_arcs[from[i]][X];
                if (arcs.empty())
                    return;
                step.state[i] = arcs[0].next;
                step.weight += arcs[0].weight;
            }
            size_t index = size_t(from[2]) * (N_CN + 2) + X;
            if (last_stage->offset[index] == last_stage->offset[index + 1])
                return;
            const auto &arc = last_stage->arcs[last_stage->offset[index]];
            step.state[2] = arc.next;
            step.weight += arc.weight;
            if (bounded && !fresh) { // the chromosome ends: every stage ends here
                int parent = pz;
                for (int i = 0; i < wgds; ++i) {
                    step.boundaries += end_a(parent, ph[i]);
                    parent = 2 * ph[i];
                }
                step.boundaries += end_a(parent, pc);
                if (step.boundaries >= NONE)
                    return;
            }
            out.push_back(step);
            return;
        }
        auto cost = [&](int pu, int u, int pv, int v) {
            return !bounded ? 0 : fresh ? end_a(u, v) : edge_a(pu, u, pv, v);
        };
        auto last = [&](int parent_previous, int parent, const Step &step) { // the A over the children
            size_t index = size_t(from[2]) * (N_CN + 2) + parent;
            for (int i = last_stage->offset[index]; i < last_stage->offset[index + 1]; ++i) {
                const auto &arc = last_stage->arcs[i];
                int b = cost(parent_previous, parent, pc, arc.child);
                if (b >= NONE)
                    continue;
                Step full = step;
                full.state[2] = arc.next;
                full.child = arc.child;
                full.weight += arc.weight;
                full.boundaries += b;
                out.push_back(full);
            }
        };
        if (wgds == 0) {
            last(pz, z, Step());
            return;
        }
        for (const auto &first : model->ad_arcs[from[0]][z]) {
            int m = first.doubled / 2, b = cost(pz, z, ph[0], m);
            if (b >= NONE)
                continue;
            Step one;
            one.state[0] = first.next;
            one.hidden[0] = m;
            one.weight = first.weight;
            one.boundaries = b;
            if (wgds == 1) {
                last(2 * ph[0], first.doubled, one);
                continue;
            }
            for (const auto &second : model->ad_arcs[from[1]][first.doubled]) {
                int m2 = second.doubled / 2, b2 = cost(2 * ph[0], first.doubled, ph[1], m2);
                if (b2 >= NONE)
                    continue;
                Step two = one;
                two.state[1] = second.next;
                two.hidden[1] = m2;
                two.weight += second.weight;
                two.boundaries += b2;
                last(2 * ph[1], second.doubled, two);
            }
        }
    }
    void start(int *state) const {
        state[0] = state[1] = 0;
        for (int i = 0; i < wgds; ++i)
            state[i] = model->ad.Start();
        state[2] = last_stage->start;
    }
    double suffix(const int *state) const { return last_stage->backward[state[2]]; }
    double final(const int *state) const {
        double total = last_stage->final[state[2]];
        for (int i = 0; i < wgds; ++i)
            total += model->ad.Final(state[i]).Value();
        return total;
    }
    // Fewest boundaries of this side at a chromosome end (column i, ancestor z), over the children
    int end_min(int i, int z) const {
        int best = NONE;
        for (int c = 0; c < N_CN; ++c)
            if (masks[i] & (1 << c)) {
                int value = chromosome_bound::END1[wgds][z * N_CN + c];
                if (value != 255)
                    best = std::min(best, value);
            }
        return best;
    }
    // Fewest boundaries of this side between columns i and i + 1 (ancestor z, then z2)
    int edge_min(int i, int z, int z2) const {
        int best = NONE, row = (z * N_CN + z2) * N_CN * N_CN;
        for (int c = 0; c < N_CN; ++c)
            if (masks[i] & (1 << c))
                for (int c2 = 0; c2 < N_CN; ++c2)
                    if (masks[i + 1] & (1 << c2)) {
                        int value = chromosome_bound::EDGE1[wgds][row + c * N_CN + c2];
                        if (value != 255)
                            best = std::min(best, value);
                    }
        return best;
    }
};

struct Result {
    bool supported = true;  // false: a column mixes X and copy numbers; nothing was searched
    double cost = infinity; // infinity: nothing within the cap
    // With 'retain': every optimal path (ties = true) or at least one (ties = false), costs 0;
    // input labels spell the ancestor, output labels the child of the right side.
    Vec tight;
};

// left = nullptr: one side, the ancestor is the word 'parent'. Costs exclude the WGD charge.
// left / right: base(message, k > 0) / base(message, j > 0) of the two messages.
// ties: keep every optimal answer (cost == cap included); otherwise the cost alone matters.
static Result search(Model &model, const Base *left, const Base &right, int k, int j,
                     const std::string *parent, double cap, bool ties, bool retain) {
    Result out;
    const int length = right.length;
    if (cap < 0)
        return out;
    Side r{&model, &right, j, right.masks}, l{&model, left, k, left ? left->masks : right.masks};
    if ((left && left->length != length) || (parent && int(parent->size()) != length))
        return out;
    const int x_bit = 1 << X;
    std::vector<int> fixed(length, -1); // the parent's copy number per column
    for (int i = 0; i < length; ++i) {
        bool x = r.masks[i] == x_bit;
        if ((!x && (r.masks[i] & x_bit)) || (left && (l.masks[i] == x_bit) != x) ||
            (left && !x && (l.masks[i] & x_bit))) {
            out.supported = false;
            return out;
        }
        if (parent) {
            fixed[i] = (*parent)[i] == 'X' ? X : cn_of((*parent)[i]);
            if ((fixed[i] == X) != x)
                return out;
        }
    }
    auto is_x = [&](int i) { return r.masks[i] == x_bit; };
    auto end_min = [&](int i, int z) {
        return std::min(NONE, r.end_min(i, z) + (left ? l.end_min(i, z) : 0));
    };
    // rest[i][z]: the fewest boundaries after column i when the ancestor is z there (z = X: a
    // separator column). start: the fewest boundaries of the whole piece.
    std::vector<std::array<int, N_CN + 1>> rest(length);
    auto opening = [&](int i) { // fewest boundaries from column i on, when a chromosome starts at i
        if (i == length)
            return 0;
        if (is_x(i))
            return rest[i][X];
        int best = NONE;
        for (int z = 0; z < N_CN; ++z)
            if (rest[i][z] < NONE && (fixed[i] < 0 || fixed[i] == z))
                best = std::min(best, end_min(i, z) + rest[i][z]);
        return std::min(best, NONE);
    };
    for (int i = length - 1; i >= 0; --i) {
        rest[i].fill(NONE);
        if (is_x(i)) {
            rest[i][X] = opening(i + 1);
            continue;
        }
        bool ends = i + 1 == length || is_x(i + 1);
        int after = ends ? opening(i + 1) : 0;
        for (int z = 0; z < N_CN; ++z) {
            if (fixed[i] >= 0 && fixed[i] != z)
                continue;
            int best = NONE;
            if (ends)
                best = end_min(i, z) + after;
            else
                for (int z2 = 0; z2 < N_CN; ++z2) {
                    if (rest[i + 1][z2] >= NONE)
                        continue;
                    int edge = r.edge_min(i, z, z2) + (left ? l.edge_min(i, z, z2) : 0);
                    best = std::min(best, edge + rest[i + 1][z2]);
                }
            rest[i][z] = std::min(best, NONE);
        }
    }
    const int start = opening(0);
    if (start >= NONE || (start + 1) / 2 > cap)
        return out;

    struct Node {
        std::array<int, 6> state; // left chain, right chain
        int depth;                // the last column read; -1 at the start
        double g, h;              // distance; the cheapest completions of the two Bases alone
        // The stored path p (header comment): its boundaries, its cost, its last column
        int boundaries;
        double path_g;
        signed char z, hidden[4], child[2];
        double path_h;            // ceil((boundaries + rest) / 2) - path_g
    };
    struct Hash {
        size_t operator()(const std::array<int, 6> &key) const {
            uint64_t h = 1469598103934665603ull;
            for (int v : key)
                h = (h ^ uint32_t(v)) * 1099511628211ull;
            return h;
        }
    };
    std::vector<Node> nodes;
    std::unordered_map<std::array<int, 6>, int, Hash> ids;
    struct Entry {
        double f, g;
        int node;
        bool operator<(const Entry &other) const { // priority_queue: the smallest f first, then the larger g
            return f != other.f ? f > other.f : g < other.g;
        }
    };
    std::priority_queue<Entry> heap;

    if (right.start < 0 || (left && left->start < 0))
        return out;
    auto h_of = [&](const std::array<int, 6> &state) {
        return r.suffix(&state[3]) + (left ? l.suffix(&state[0]) : 0);
    };
    Node first{};
    if (left)
        l.start(&first.state[0]);
    r.start(&first.state[3]);
    first.depth = -1;
    first.z = -1;
    first.h = h_of(first.state);
    first.path_h = (start + 1) / 2;
    nodes.push_back(first);
    ids.emplace(first.state, 0);
    heap.push({std::max(first.h, first.path_h), 0, 0});

    double best = (start + 1) / 2; // the cost limit, then the best answer
    double dropped = infinity;     // the cheapest value above the limit
    bool found = false;
    auto too_much = [&](double value) {
        if (!std::isfinite(value))
            return true;
        if (value > best) {
            dropped = std::min(dropped, value);
            return true;
        }
        return !ties && found && value >= best;
    };
    const std::vector<Side::Step> no_left(1);
    std::vector<Side::Step> ls, rs;
    // The steps of both sides from 'node' on ancestor copy number z; false: none
    auto expand = [&](const Node &node, int z, bool bounded) {
        bool fresh = node.z < 0 || node.z == X;
        r.steps(&node.state[3], fresh, node.z, &node.hidden[2], node.child[1], z, bounded, rs);
        if (rs.empty())
            return false;
        if (left)
            l.steps(&node.state[0], fresh, node.z, &node.hidden[0], node.child[0], z, bounded, ls);
        return !left || !ls.empty();
    };
    auto key_of = [](const Side::Step &a, const Side::Step &b) {
        return std::array<int, 6>{a.state[0], a.state[1], a.state[2], b.state[0], b.state[1], b.state[2]};
    };
    auto first_z = [&](int column) { return is_x(column) ? X : fixed[column] >= 0 ? fixed[column] : 0; };
    auto last_z = [&](int column) { return is_x(column) ? X : fixed[column] >= 0 ? fixed[column] : N_CN - 1; };

    const Node origin = nodes[0];
    while (true) { // one round per cost limit
    while (!heap.empty()) {
        Entry entry = heap.top();
        heap.pop();
        if (too_much(entry.f))
            break;
        const Node node = nodes[entry.node];
        if (entry.g != node.g)
            continue; // an older entry of this state
        double f = node.g + std::max(node.h, node.path_h);
        if (f > entry.f) { // the stored path got better since this entry was pushed
            heap.push({f, node.g, entry.node});
            continue;
        }
        int depth = node.depth + 1;
        if (depth == length) {
            double value = node.g + r.final(&node.state[3]) + (left ? l.final(&node.state[0]) : 0);
            if (std::isfinite(value) && (value < best || (!found && value <= best))) {
                best = value;
                found = true;
            }
            continue;
        }
        for (int z = first_z(depth); z <= last_z(depth); ++z) {
            if (rest[depth][z] >= NONE || !expand(node, z, true))
                continue;
            for (const auto &a : left ? ls : no_left)
                for (const auto &b : rs) {
                    double weight = a.weight + b.weight, g = node.g + weight;
                    // The stored path of 'node', one column longer
                    int boundaries = node.boundaries + a.boundaries + b.boundaries;
                    double path_g = node.path_g + weight;
                    double path_h = (boundaries + rest[depth][z] + 1) / 2 - path_g;
                    const auto key = key_of(a, b);
                    double h = h_of(key);
                    if (too_much(g + std::max(h, path_h)))
                        continue;
                    auto inserted = ids.emplace(key, int(nodes.size()));
                    if (inserted.second) {
                        nodes.push_back({key, depth, g, h, boundaries, path_g, (signed char)z,
                                         {a.hidden[0], a.hidden[1], b.hidden[0], b.hidden[1]},
                                         {a.child, b.child}, path_h});
                        heap.push({g + std::max(h, path_h), g, inserted.first->second});
                        continue;
                    }
                    Node &target = nodes[inserted.first->second];
                    if (path_h > target.path_h) {
                        target.boundaries = boundaries;
                        target.path_g = path_g;
                        target.z = z;
                        target.hidden[0] = a.hidden[0];
                        target.hidden[1] = a.hidden[1];
                        target.hidden[2] = b.hidden[0];
                        target.hidden[3] = b.hidden[1];
                        target.child[0] = a.child;
                        target.child[1] = b.child;
                        target.path_h = path_h;
                    }
                    if (g < target.g) {
                        target.g = g;
                        heap.push({g + std::max(target.h, target.path_h), g, inserted.first->second});
                    }
                }
        }
    }
        if (found || dropped > cap) // dropped = infinity: nothing left to try
            break;
        best = dropped;
        dropped = infinity;
        nodes.assign(1, origin);
        ids.clear();
        ids.emplace(origin.state, 0);
        heap = {};
        heap.push({std::max(origin.h, origin.path_h), 0, 0});
    }
    if (!found)
        return out;
    out.cost = best;
    if (!retain)
        return out;
    // The tight graph: the arcs with g(u) + w == g(v), finals with g + final == best. Every path
    // from the start to a final state costs exactly 'best'.
    for (size_t u = 0; u < nodes.size(); ++u)
        out.tight.AddState();
    out.tight.SetStart(0);
    for (size_t u = 0; u < nodes.size(); ++u) {
        const Node node = nodes[u];
        int depth = node.depth + 1;
        if (depth == length) {
            if (node.g + r.final(&node.state[3]) + (left ? l.final(&node.state[0]) : 0) == best)
                out.tight.SetFinal(u, W::One());
            continue;
        }
        for (int z = first_z(depth); z <= last_z(depth); ++z) {
            if (!expand(node, z, false))
                continue;
            for (const auto &a : left ? ls : no_left)
                for (const auto &b : rs) {
                    auto target = ids.find(key_of(a, b));
                    if (target != ids.end() && node.g + a.weight + b.weight == nodes[target->second].g)
                        out.tight.AddArc(u, Arc(z + 1, b.child + 1, W::One(), target->second));
                }
        }
    }
    fst::Connect(&out.tight);
    check(out.tight);
    return out;
}
} // namespace chain
