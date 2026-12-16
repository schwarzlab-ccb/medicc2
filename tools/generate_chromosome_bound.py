"""Generate medicc/fstengine/src/chromosome_constants.hpp

The tables are boundary relaxations of the fstengine model A (D A)^k, k = 0, 1, 2,
with A = L_LOH o G and the capped doubling D(c) = min(2c, 8). Each interval event
contributes an opening and a closing boundary. Compatibility between boundaries
is relaxed, each boundary is minimised independently, and the sum
divided by two (rounds up) is an admissible lower bound on the event count.
L_LOH permits interval loss depth beyond the CN when the output reaches zero;
gain is its non-resurrecting counterpart. WGD costs are added outside the tables.

usage: python tools/generate_chromosome_bound.py
"""
import itertools
from pathlib import Path

import numpy as np

OUTPUT = Path(__file__).resolve().parents[1] / "medicc" / "fstengine" / "src" / "chromosome_constants.hpp"
INF = 10000


def minplus(a, b):
    out = np.full((len(a), b.shape[1]), INF, dtype=np.int32)
    for k in range(a.shape[1]):
        np.minimum(out, a[:, k:k+1] + b[k:k+1, :], out=out)
    return out


# The interval function answer, for one copy-number bin: how many events of this FST must cover it to
# turn copy number `source` into `target`? They return (lo, hi), the fewest and the most events,
# or None if no number of events can do it.

def interval_l_loh(source, target):
    """Losses (L_LOH): each event takes away 1.0 is a floor: extra losses keep it at 0 (LOH)."""
    if target > source:
        return None
    return (source - target, 8) if target == 0 else (source - target, source - target)


def interval_g(source, target):
    """Gain (G): each event adds 1. A 0 is never gained and a gain never makes a 0."""
    if source == target == 0:
        return 0, 8
    if 0 < source <= target:
        return target - source, target - source
    return None


def interval_g2(source, target):
    """One optional capped segmental doubling. Both zero and eight can be bridged."""
    if source == 0:
        return (0, 1) if target == 0 else None
    counts = [d for d in range(2) if min(8, source * 2 ** d) == target]
    return (counts[0], counts[-1]) if counts else None


def boundary_cost(caps):
    """The fewest event boundaries for the (lo, hi) of each column (one column: a chromosome end;
    two columns: neighbours). INF if a column is impossible."""
    if any(c is None for c in caps):
        return INF
    if len(caps) == 1:
        # A chromosome end: every event that covers this column must start (or end) here.
        return caps[0][0]
    (lo, hi), (lo2, hi2) = caps
    return max(0, lo-hi2, lo2-hi)

# The primitive tables: one per FST, out[i, j] = the fewest boundaries to turn state i into
# state j with that FST alone (INF if it cannot). A state is one copy number (a chromosome end)
# or a pair (left, right) of neighbouring copy numbers; each column of the state is checked
# with the FST's interval function, then boundary_cost combines them.

def primitive_l_loh(states):
    out = np.full((len(states), len(states)), INF, dtype=np.int32)
    for i, source in enumerate(states):
        for j, target in enumerate(states):
            out[i, j] = boundary_cost([interval_l_loh(s, t) for s, t in zip(source, target)])
    return out

def primitive_g(states):
    out = np.full((len(states), len(states)), INF, dtype=np.int32)
    for i, source in enumerate(states):
        for j, target in enumerate(states):
            out[i, j] = boundary_cost([interval_g(s, t) for s, t in zip(source, target)])
    return out

def primitive_g2(states):
    out = np.full((len(states), len(states)), INF, dtype=np.int32)
    for i, source in enumerate(states):
        for j, target in enumerate(states):
            out[i, j] = boundary_cost([interval_g2(s, t) for s, t in zip(source, target)])
    return out

# The table for the whole model. endpoint = True: states are one copy number 0..8 (9 states);
# endpoint = False: states are pairs (left, right) of neighbours (81 states). capped = True: the
# doubling is D(c) = min(2c, 8); capped = False: no doubling above 4 (main only uses capped = True).
# x2_passes = True: B = A S A S A (two single-layer segmental doubling passes).
# directed = True: the tables of one branch (parent -> child), not of a pair of branches.
def tables(endpoint, capped, x2_passes=False, directed=False):
    if endpoint:
        states = list(itertools.product(range(9), repeat=1)) # [(0.), (1.), ..., (8.)]
    else:
        states = list(itertools.product(range(9), repeat=2)) # [(0,0), (0, 1), ..., (8,8)]

    ids = {s: i for i, s in enumerate(states)}
    # A = L_LOH o G: first the losses, then the gains
    a = minplus(primitive_l_loh(states), primitive_g(states))
    if x2_passes:
        base = a
        s = primitive_g2(states)
        for _ in range(2):
            a = minplus(minplus(a, s), base)
    # D: one WGD doubles every column, at no cost here (WGD costs are added outside the tables)
    d = np.full_like(a, INF)
    for i, source in enumerate(states):
        if capped or max(source) <= 4:
            target = tuple(min(8, 2*c) for c in source)
            d[i, ids[target]] = 0
    # One branch (parent -> child) with k WGDs: A, ADA, ADADA for k = 0, 1, 2.
    branches = [a]
    for _ in range(2):
        branches.append(minplus(minplus(branches[-1], d), a))
    if directed:
        # One branch only, index k: [parent state, child state]. 255 = impossible.
        return np.minimum(np.stack(branches), 255)
    # Two branches from a common ancestor z, one with ka WGDs to x and one with kb WGDs to y:
    #   minplus(bx.T, by)[x,y] = min over z of bx[z, x] + by[z, y]
    # 9 tables, index 3 * ka + kb
    return np.stack([minplus(x.T, y) for x in branches for y in branches])


# Write the tables as C++ constants: END[9][9*9] (one copy number) and EDGE[9][81*81]
# (neighbour pairs); each row is one (ka, kb) table, flattened. END_PASSES / EDGE_PASSES: the same
# for the model with x2 gains. *_DIRECTED: one branch with k = 0, 1, 2 WGDs (3 rows), index
# parent state * number of states + child state; 255 marks an impossible branch.
def main():
    text = '// Generated by tools/generate_chromosome_bound.py.\n'
    text += '// Capped D(c)=min(2*c,8); branch index 3*ka+kb. WGD costs excluded.\n'
    text += '// _PASSES: the model with x2 gains. _DIRECTED: one branch, index = WGDs, 255 = impossible.\n'
    text += '#pragma once\nnamespace chromosome_bound {\n'
    for name, endpoint, x2_passes, directed in [
            ('END', True, False, False), ('EDGE', False, False, False),
            ('END_PASSES', True, True, False), ('EDGE_PASSES', False, True, False),
            ('END_DIRECTED', True, False, True), ('EDGE_DIRECTED', False, False, True),
            ('END_DIRECTED_PASSES', True, True, True), ('EDGE_DIRECTED_PASSES', False, True, True)]:
        table = tables(endpoint, True, x2_passes, directed)
        table = table.reshape(len(table), -1)
        # every pair of profiles has a common ancestor; a directed branch can be impossible (255)
        assert 0 <= table.min() and (table.max() < 255 or directed)
        assert table[table < 255].max() < 254
        text += f'static constexpr unsigned char {name}[{len(table)}][{table.shape[1]}] = {{\n'
        text += ''.join(' {' + ','.join(map(str, row)) + '},\n' for row in table)
        text += '};\n'
    text += '\n} // namespace chromosome_bound\n'
    OUTPUT.write_text(text)
    print(f'Wrote {OUTPUT}')

if __name__ == '__main__':
    main()
