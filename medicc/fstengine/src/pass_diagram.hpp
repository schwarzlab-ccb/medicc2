#pragma once

#include "pass_depth.hpp"
#include <type_traits>

// For expensive scalar pairs, store the restricted distance function
// on the active interval counts as an edge-weighted decision diagram.
// Each level reads one count.
// Entries below a common node have the same residual cost function.
namespace passes::diagram {
constexpr int absent = 100000;
struct Link {
    int id = 0, cost = absent;
    Link add(int delta) const { return cost == absent ? Link{} : Link{id, cost + delta}; }
    bool operator==(const Link &r) const { return id == r.id && cost == r.cost; }
};
using Node = std::array<Link, 9>;

inline uint64_t mix(uint64_t x) {
    x ^= x >> 32;
    x *= UINT64_C(0xd6e8feb86659fd93);
    x ^= x >> 32;
    return x;
}

// The interning index stores node numbers. The two operation caches
// store the full argument key as well, so collisions cannot change a score.
class Memo {
    struct Slot {
        uint64_t key = 0;
        Link value;
    };
    static constexpr size_t limit = 1u << 18;
    std::vector<Slot> slots;
    size_t used = 0;
    size_t locate(uint64_t key) const {
        auto i = mix(key) & (slots.size() - 1);
        // At the limit use a direct-mapped cache for both lookups and
        // insertions. A full table has no empty slot to end a probe.
        if (slots.size() == limit) return i;
        while (slots[i].key && slots[i].key != key) i = (i + 1) & (slots.size() - 1);
        return i;
    }
  public:
    bool get(uint64_t key, Link &v) const {
        if (slots.empty()) return false;
        const auto &s = slots[locate(key + 1)];
        if (s.key != key + 1) return false;
        v = s.value;
        return true;
    }
    void put(uint64_t key, Link v) {
        if (slots.size() < limit && 2 * used >= slots.size()) {
            std::vector<Slot> old;
            old.swap(slots);
            slots.resize(std::max<size_t>(16, 2 * old.size()));
            for (auto s : old)
                if (s.key) slots[locate(s.key)] = s;
        }
        auto &slot = slots[locate(key + 1)];
        if (!slot.key) ++used;
        slot = {key + 1, v};
    }
    void trim() {
        if (slots.size() > 256) *this = Memo{};
    }
    void clear() {
        if (!used) return;
        for (auto &s : slots) s.key = 0;
        used = 0;
    }
};

// For an input zero, any count can be carried through without affecting
// output. If a loss gives zero, its permissible counts form [input,8].
// Allow any such value here. Projecting the previous count onto that
// interval at each bin recovers the primitive's carry rule at no extra
// total variation (the excess distance telescopes to the next bin).
struct Maps {
    // op, whether followed by a WGD, direction, count, input mask
    uint16_t next[3][2][2][9][512] = {};
    // For a change from q to d, these are the outputs reachable
    // with fewer boundaries, including q but excluding d.
    uint16_t between[3][2][2][9][9][512] = {};
    explicit Maps(const Primitives &p) {
        for (int op = 0; op < 3; ++op)
            for (int wgd = 0; wgd < 2; ++wgd)
                for (int d = 0; d <= bits[op]; ++d) {
                    auto &f = next[op][wgd][0][d], &r = next[op][wgd][1][d];
                    for (int z = 0; z < 9; ++z)
                        for (int q = 0; q <= bits[op]; ++q)
                            for (auto t : p.table[op][q][z]) {
                                if (t.depth != d) continue;
                                int v = wgd ? p.doubled[t.value] : t.value;
                                if (v < 0) continue;
                                f[1 << z] |= 1 << v;
                                r[1 << v] |= 1 << z;
                            }
                    for (int s = 1; s < 512; ++s) {
                        f[s] = f[s & -s] | f[s & (s - 1)];
                        r[s] = r[s & -s] | r[s & (s - 1)];
                    }
                }
        for (int op = 0; op < 3; ++op)
            for (int wgd = 0; wgd < 2; ++wgd)
                for (int rev = 0; rev < 2; ++rev)
                    for (int q = 0; q <= bits[op]; ++q)
                        for (int d = 0; d <= bits[op]; ++d)
                            for (int l = q; l != d; l += q < d ? 1 : -1)
                                for (int m = 0; m < 512; ++m)
                                    between[op][wgd][rev][q][d][m] |= next[op][wgd][rev][l][m];
    }
};
inline const Maps &maps(const Primitives &p) {
    if (p.doubled[8] < 0) {
        static const Maps uncapped(p);
        return uncapped;
    }
    static const Maps capped(p);
    return capped;
}

// Restricted trials can prove feasibility only. Each arm can use
// a different suffix of ASASA. The full diagram alone can reject.
enum class Trial { Full, Units, LeftASA, RightASA, BothASA, LastA, LastASA };

// Keep the last 2, 5 or 8 primitives of each block (A, ASA, ASASA).
// A skipped prefix has zero open counts, so it emits the identity.
// Including the final G preserves the WGD following each nonfinal B.
inline int suffix_stages(Trial trial, bool left, bool final) {
    switch (trial) {
    case Trial::Units: return 2;
    case Trial::LeftASA: return left ? 5 : 2;
    case Trial::RightASA: return left ? 2 : 5;
    case Trial::BothASA: return 5;
    case Trial::LastA: return final ? stages : 2;
    case Trial::LastASA: return final ? stages : 5;
    case Trial::Full: return stages;
    }
    return stages;
}

class Layer {
    std::vector<Node> nodes;
    std::vector<int> index;
    Memo sums, visited;
    const uint16_t (*step)[512] = nullptr;
    const uint16_t (*between)[9][512] = nullptr;
    int n = 0;
    bool left = false, pivot = false, exclude_next = false, loss = false;

    size_t hash(const Node &v) const {
        uint64_t code = 0;
        for (int i = 0; i < n; ++i)
            code = code * 33456743 + uint64_t(v[i].id) * 129 + v[i].cost;
        return mix(code) & (index.size() - 1);
    }
    Link intern(Node &v) {
        int base = absent;
        for (int i = 0; i < n; ++i) base = std::min(base, v[i].cost);
        if (base == absent) return {};
        for (int i = 0; i < n; ++i)
            if (v[i].cost != absent) v[i].cost -= base;
        if (2 * nodes.size() >= index.size()) {
            index.assign(std::max<size_t>(16, 2 * index.size()), -1);
            for (int id = 0; id < int(nodes.size()); ++id) {
                size_t i = hash(nodes[id]);
                while (index[i] >= 0) i = (i + 1) & (index.size() - 1);
                index[i] = id;
            }
        }
        size_t i = hash(v);
        while (index[i] >= 0) {
            if (nodes[index[i]] == v) return {index[i], base};
            i = (i + 1) & (index.size() - 1);
        }
        int id = int(nodes.size());
        index[i] = id;
        nodes.push_back(v);
        return {id, base};
    }

    // Tropical sum, i.e. the cheaper path for each count vector.
    Link merge(Link x, Link y) {
        if (x.cost > y.cost || (x.cost == y.cost && x.id > y.id)) std::swap(x, y);
        if (x.id == y.id || y.cost == absent) return x;
        if (n == 1) return (this + 1)->merge(x, y);
        int extra = y.cost - x.cost;
        uint64_t key = (uint64_t(x.id) << 36) | (uint64_t(y.id) << 8) | extra;
        Link w;
        bool cacheable = x.id < (1 << 28) && y.id < (1 << 28);
        if (!cacheable || !sums.get(key, w)) {
            Node v;
            for (int i = 0; i < n; ++i)
                v[i] = (this + 1)->merge(nodes[x.id][i], nodes[y.id][i].add(extra));
            w = intern(v);
            if (cacheable) sums.put(key, w);
        }
        return w.add(x.cost);
    }

  public:
    void setup(const Maps &ops, int h, int k, bool backwards, bool positive, bool other, Trial trial) {
        left = backwards;
        pivot = !left && !h;
        int op = h % stages % 3;
        n = bits[op] + 1;
        if (positive && (h == 1 || (!h && !other))) n = 1;
        if (h % stages < stages - suffix_stages(trial, left, h / stages == k)) n = 1;
        exclude_next = (positive && op == (left ? 1 : 0)) || (left && !h);
        loss = op == 0 && h / stages == k;
        bool wgd = h % stages == stages - 1 && h / stages < k;
        step = ops.next[op][wgd][left];
        between = ops.between[op][wgd][left];
    }
    // A fixed prefix prevents normalizing the two initial losses.
    void preserve_losses() { exclude_next = false; }
    void freeze() {
        sums = Memo{};
        visited = Memo{};
        std::vector<int>().swap(index);
    }
    // Query the minimum over suffix costs plus the distance from
    // the fixed prefix counts. Only full, unlocked layers are used.
    bool fits(int id, const int *query, int room) const {
        if (!n) return true;
        for (int d = 0; d < n; ++d) {
            auto v = nodes[id][d];
            int left = room - v.cost - std::abs(d - *query);
            if (left >= 0 && (this + 1)->fits(v.id, query + 1, left)) return true;
        }
        return false;
    }
    size_t size() const { return nodes.size(); }
    void zero() {
        Node v;
        v[0] = {0, 0};
        nodes.push_back(v);
    }
    void reset() {
        nodes.clear();
        std::fill(index.begin(), index.end(), -1);
        sums.clear();
        visited.clear();
    }
    void prepare_filter() { visited.clear(); }

    void trim() {
        // Keep only small allocations across chromosome searches.
        if (nodes.capacity() > 64) std::vector<Node>().swap(nodes);
        if (index.size() > 128) std::vector<int>().swap(index);
        sums.trim();
        visited.trim();
    }

    // Only a feasibility decision is needed at the last observation.
    // End every interval here. For an old count q and a new d the
    // boundary cost is |d-q| + d = q + 2 max(0, d-q). All d <= q
    // can therefore propagate one union of masks at exactly the same
    // cost. Locks and nearer masks discard dominated paths only.
    // They are unnecessary for feasibility here: all remaining
    // transitions are legal and every interval closes at this bin.
    // No new diagram, normalization or traceback is required.
    bool finish(int id, int mask, int target, const Layer *old, int budget) {
        if (!n) return mask & target;
        if (n == 1) return (this + 1)->finish(id, mask, target, old + 1, budget);
        uint64_t key = (uint64_t(id) << 16) | (mask << 7) | budget;
        Link unused;
        if (visited.get(key, unused)) return false;
        for (int q = 0; q < n; ++q) {
            const auto &p = old->nodes[id][q];
            int left = budget - p.cost - q;
            if (left < 0) continue;
            int both = 0;
            for (int d = 0; d <= q; ++d) both |= step[d][mask];
            if (both && (this + 1)->finish(p.id, both, target, old + 1, left)) return true;
            for (int d = q + 1; d < n && left >= 2; ++d) {
                left -= 2;
                int next = step[d][mask];
                if (next && (this + 1)->finish(p.id, next, target, old + 1, left)) return true;
            }
        }
        // Only failures survive a depth-first search for one witness.
        visited.put(key, {});
        return false;
    }

    // On the left arm walk from the observation back to the possible
    // parents. On the right walk forward from this same set. A state
    // in 'nearer' can also be reached by changing a strict subset of the
    // interval boundaries. Such a solution dominates the longer move:
    // defer the omitted changes until the following bin (triangle inequality).
    Link advance(int id, int mask, int target, const Layer *old, int budget, bool end,
                 bool locked = false, int nearer = 0) {
        if (!n) return (mask & ~nearer & target) ? Link{0, 0} : Link{};
        // A forced zero stage is the identity, has no boundary cost,
        // and its only outgoing edge has zero residual cost. Use its
        // child's identifier directly. A lock applies to one stage.
        if (n == 1)
            return (this + 1)->advance(id, mask, target, old + 1, budget, end, false, nearer);
        uint64_t key = (uint64_t(id) << 28) | (nearer << 19) | (mask << 10) | (locked << 8) | budget;
        Link w;
        if (visited.get(key, w)) return w;
        Node v;
        bool found = false;
        // A previous node often has one affordable outgoing count.
        // Enumerate only the new counts within its boundary budget.
        for (int q = 0; q < n; ++q) {
            auto p = old->nodes[id][q];
            int left = budget - p.cost;
            if (left < 0) continue;
            int last = locked ? 0 : std::min(n - 1, q + left);
            for (int d = std::max(0, q - left); d <= last; ++d) {
                int cost = std::abs(d - q) + (end ? d : 0);
                if (cost > left) continue;
                int m = step[d][mask], alt = step[d][nearer];
                if (!(m & ~alt)) continue;
                alt |= between[q][d][mask | nearer];
                if (!(m & ~alt)) continue;
                auto z = (this + 1)->advance(p.id, m, target, old + 1, left - cost,
                                             end, d && exclude_next, alt);
                if (z.cost == absent) continue;
                found = true;
                auto link = z.add(p.cost + cost);
                v[d] = v[d].cost == absent ? link : (this + 1)->merge(v[d], link);
            }
        }
        if (found) w = intern(v);
        visited.put(key, w);
        return w;
    }

    // Restrict the diagram to states that can still close within the
    // budget. The set at the pivot may include parents that will not
    // reach the right observation. Minimizing over that superset and
    // both saturation flags is conservative.
    template <class Table>
    Link filter(int id, int mask, int target, const Estimate<Table> &t, int room,
                int a = 0, int b = 0, int la = 0, int lb = 0, int parents = 0) {
        if (room < a + b) return {};
        if (!n) {
            if (!(mask & target)) return {};
            constexpr int D = Table::levels;
            int x = std::min(D - 1, a), y = std::min(D - 1, b);
            for (int z = 0; z <= 8; ++z) {
                if (!(parents & (1 << z))) continue;
                if constexpr (std::is_same_v<Table, LossTable>) {
                    for (int da : {0, D})
                        for (int db : {0, D})
                            if (t.marked[z][x + 2 * D * la + da][y + 2 * D * lb + db] <= room)
                                return {0, 0};
                } else if (t.tail[z][x][y] <= room) {
                    return {0, 0};
                }
            }
            return {};
        }
        if (pivot) parents = mask;
        if (n == 1)
            return (this + 1)->filter(id, mask, target, t, room, a, b, la, lb, parents);
        // The fields below use fewer than 39 bits altogether. Bypass
        // memoization if the remaining 25 cannot hold the node number.
        bool cacheable = id < (1 << 25);
        uint64_t key = ((((((uint64_t(id) * 512 + mask) * 512 + parents) * 64 + room)
                            * 32 + a) * 32 + b) * 5 + la) * 5 + lb;
        Link w;
        if (cacheable && visited.get(key, w)) return w;
        Node v;
        bool changed = false, found = false;
        for (int d = 0; d < n; ++d) {
            auto p = nodes[id][d];
            if (p.cost == absent) continue;
            if (p.cost <= room) {
                int l = loss && std::is_same_v<Table, LossTable> ? d : 0;
                v[d] = (this + 1)->filter(p.id, step[d][mask], target, t, room - p.cost,
                                         a + (left ? d : 0), b + (left ? 0 : d),
                                         std::min(4, la + (left ? l : 0)),
                                         std::min(4, lb + (left ? 0 : l)), parents).add(p.cost);
            }
            changed |= !(v[d] == p);
            found |= v[d].cost != absent;
        }
        // A node already belongs to this layer and is normalized.
        if (found) w = changed ? intern(v) : Link{id, 0};
        if (cacheable) visited.put(key, w);
        return w;
    }
};

// Only the scalar search uses the scratch diagrams. It is not recursive.
// Each worker keeps the allocation, never the contents of a solved query.
// A separate terminal layer is required when the next search is shorter.
struct Scratch {
    std::vector<Layer> a, b;
    void start(int size) {
        a.resize(size);
        b.resize(size);
        a.back() = Layer{};
        b.back() = Layer{};
        for (auto &layer : a) layer.reset();
    }
    void trim() {
        for (auto &layer : a) layer.trim();
        for (auto &layer : b) layer.trim();
    }
};

// The caller uses this representation only up to 30 events. Thus an
// affordable state has depth <=30 and residual boundary cost <=60.
template <class Table>
inline bool feasible(const Primitives &parts, const std::string &x, const std::string &y,
                     int k, int j, int budget, const std::vector<Estimate<Table>> &suffix,
                     Trial trial = Trial::Full) {
    const auto &ops = maps(parts);
    // For ordinary A, the final L,G are the entire allowed block.
    // Full search still has no work or per-column trial limit.
    const Trial layout = parts.segmental ? trial : Trial::Units;
    // Keep the new short trials small. Like the older pre-WGD trials,
    // a work stop here only means that we must try a broader search.
    const bool pre_wgd = trial == Trial::LastA || trial == Trial::LastASA;
    const size_t trial_limit = pre_wgd ? (trial == Trial::LastA ? 120000 : 240000) : 12000;
    static thread_local Scratch scratch;
    scratch.start(stages * (k + j + 2) + 1);
    struct Trim {
        Scratch &s;
        ~Trim() { s.trim(); }
    } trim{scratch};
    auto &a = scratch.a, &b = scratch.b;
    bool px = x.find('0') == std::string::npos, py = y.find('0') == std::string::npos;
    for (auto *v : {a.data(), b.data()}) {
        for (int h = (k + 1) * stages - 1; h >= 0; --h) (v++)->setup(ops, h, k, true, px, py, layout);
        for (int h = 0; h < (j + 1) * stages; ++h) (v++)->setup(ops, h, j, false, py, px, layout);
    }
    for (auto &t : a) t.zero();
    Link root{0, 0};
    for (size_t i = 0; i < x.size(); ++i) {
        for (auto &t : b) t.reset();
        int u = 1 << (x[i] - '0'), v = 1 << (y[i] - '0');
        bool last = i + 1 == x.size();
        int room = 2 * budget - root.cost - (last ? 0 : suffix[i].best);
        if (trial != Trial::Full && !last) room = std::min(room, pre_wgd ? 3 : 5);
        if (room < 0) return false;
        if (last) return b[0].finish(root.id, u, v, a.data(), room);
        auto w = b[0].advance(root.id, u, v, a.data(), room, false);
        if (w.cost == absent) return false;
        root = w.add(root.cost);
        for (auto &t : b) t.prepare_filter();
        w = b[0].filter(root.id, u, v, suffix[i], 2 * budget - root.cost);
        if (w.cost == absent) return false;
        root = w.add(root.cost);
        if (trial != Trial::Full) {
            size_t nodes = 0;
            for (const auto &level : b) nodes += level.size();
            if (nodes > trial_limit) return false;
        }
        a.swap(b);
    }
    return true;
}
} // namespace passes::diagram
