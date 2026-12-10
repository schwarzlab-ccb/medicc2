"""Generate medicc/fstengine/src/chromosome_constants_<MAX_CN>.hpp (one file per maximum copy number)

    python tools/generate_chromosome_bound.py --max-cn 8
    python tools/generate_chromosome_bound.py --max-cn 16

The tables are boundary relaxations of the fstengine model A (D A)^k, k = 0, 1, 2,
with A = L_LOH o G and the uncapped doubling D(c) = 2c for c <= MAX_CN / 2 (no WGD above that). Each interval event
contributes an opening and a closing boundary. Compatibility between boundaries
is relaxed, each boundary is minimised independently, and the sum
divided by two (rounds up) is an admissible lower bound on the event count.
L_LOH permits interval loss depth beyond the CN when the output reaches zero;
gain is its non-resurrecting counterpart. WGD costs are added outside the tables.

usage: python tools/generate_chromosome_bound.py
"""
import argparse
import itertools
from pathlib import Path

import numpy as np

SOURCES = Path(__file__).resolve().parents[1] / "medicc" / "fstengine" / "src"
INF = 10000
MAX_CN = 16          # set by --max-cn: 8 or 16 (FSTENGINE_MAX_CN of the engine build)
N_CN = MAX_CN + 1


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
    return (source - target, MAX_CN) if target == 0 else (source - target, source - target)


def interval_g(source, target):
    """Gain (G): each event adds 1. A 0 is never gained and a gain never makes a 0."""
    if source == target == 0:
        return 0, MAX_CN
    if 0 < source <= target:
        return target - source, target - source
    return None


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

# The table for the whole model. endpoint = True: states are one copy number 0..MAX_CN (N_CN states);
# endpoint = False: states are pairs (left, right) of neighbours (N_CN^2 states). capped = True: the
# doubling is D(c) = min(2c, MAX_CN); capped = False: no doubling above MAX_CN / 2 (main uses capped = False).
def tables(endpoint, capped):
    if endpoint:
        states = list(itertools.product(range(N_CN), repeat=1)) # [(0,), (1,), ..., (MAX_CN,)]
    else:
        states = list(itertools.product(range(N_CN), repeat=2)) # [(0,0), (0, 1), ..., (MAX_CN,MAX_CN)]

    ids = {s: i for i, s in enumerate(states)}
    # A = L_LOH o G: first the losses, then the gains
    a = minplus(primitive_l_loh(states), primitive_g(states))
    # D: one WGD doubles every column, at no cost here (WGD costs are added outside the tables)
    d = np.full_like(a, INF)
    for i, source in enumerate(states):
        if capped or 2 * max(source) <= MAX_CN:
            target = tuple(min(MAX_CN, 2*c) for c in source)
            d[i, ids[target]] = 0
    # One branch (parent -> child) with k WGDs: A, ADA, ADADA for k = 0, 1, 2.
    branches = [a]
    for _ in range(2):
        branches.append(minplus(minplus(branches[-1], d), a))
    # Two branches from a common ancestor z, one with ka WGDs to x and one with kb WGDs to y:
    #   minplus(bx.T, by)[x,y] = min over z of bx[z, x] + by[z, y]
    # 9 tables, index 3 * ka + kb
    # Also the 3 one-branch tables themselves (rows: ancestor z, columns: x), for bounds that fix z.
    return np.stack([minplus(x.T, y) for x in branches for y in branches]), np.stack(branches)


# Write the tables as C++ constants: END[9][N_CN^2] (one copy number) and EDGE[9][N_CN^4]
# (neighbour pairs); each row is one (ka, kb) table, flattened. END1[3][N_CN^2] and EDGE1[3][N_CN^4]
# are the one-branch tables (k WGDs): row = the ancestor (z, or (previous z, z)), column = the
# sample (x, or (previous x, x)). END/EDGE are their minimum over the ancestor.
def main():
    global MAX_CN, N_CN
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--max-cn', type=int, choices=[8, 16], required=True, help='maximum copy number')
    MAX_CN = parser.parse_args().max_cn
    N_CN = MAX_CN + 1
    output = SOURCES / f'chromosome_constants_{MAX_CN}.hpp'
    text = f'// Generated by tools/generate_chromosome_bound.py --max-cn {MAX_CN}.\n'
    text += f'// MAX_CN = {MAX_CN}. Uncapped D(c)=2*c for c<={MAX_CN // 2}; branch index 3*ka+kb. WGD costs excluded.\n'
    text += '#pragma once\nnamespace chromosome_bound {\n'
    for name, endpoint in [('END', True), ('EDGE', False)]:
        pair, one = tables(endpoint, False)
        for suffix, table in (('', pair.reshape(9, -1)), ('1', one.reshape(3, -1))):
            assert 0 <= table.min() and table[table < INF].max() < 255
            table = np.minimum(table, 255)  # 255 = impossible
            text += f'static constexpr unsigned char {name}{suffix}[{len(table)}][{table.shape[1]}] = {{\n'
            text += ''.join(' {' + ','.join(map(str, row)) + '},\n' for row in table)
            text += '};\n'
    text += '\n} // namespace chromosome_bound\n'
    output.write_text(text)
    print(f'Wrote {output}')

if __name__ == '__main__':
    main()
