"""Tests of the fstengine model (medicc.fstengine), the default model of MEDICC2.

The engine answers are checked against references that share no code with it:

* an OpenFST oracle (``FstOracle`` below) that pushes word languages through the literal
  primitives L_LOH and G of medicc.factory and a capped doubling D, one chain A (D A)^k per
  WGD count k <= 2;
* a literal dynamic program over the L_LOH and G blocks of objects/ancestral_parts.txt;
* the frozen two-bin answers in test_data/two_bin_oracle.npz.
"""
import io
import math
import os
import pathlib
import random
import subprocess
import sys

import fstlib
import numpy as np
import pandas as pd
import pytest
from Bio import Phylo

import medicc
from medicc.fstengine import Model, ModelConfig, pairwise_distances, reconstruct
from medicc.fstengine.model import PARTS_FILE
from medicc.fstengine.shortening import pair, prepare

ROOT = pathlib.Path(__file__).parent.parent.absolute()
DATA = pathlib.Path(__file__).parent / 'test_data'
INF = 100000000
MAX_CN = 8
MAX_WGDS = 2


# --- independent OpenFST oracle ------------------------------------------------------------

def _doubling(sym, capped=True):
    """Mandatory capped WGD: c -> min(2c, 8), X -> X, cost 1 once per genome.
    Uncapped: c -> 2c only for 2c <= 8 (no arc for 5..8)."""
    f = fstlib.Fst()
    f.set_input_symbols(sym)
    f.set_output_symbols(sym)
    first, rest = f.add_state(), f.add_state()
    f.set_start(first)
    f.set_final(rest, 0)
    for c in [str(i) for i in range(MAX_CN + 1)] + ['X']:
        if not capped and c != 'X' and 2 * int(c) > MAX_CN:
            continue
        d = c if c == 'X' else str(min(2 * int(c), MAX_CN))
        f.add_arc(first, (c, d, 1, rest))
        f.add_arc(rest, (c, d, 0, rest))
    return f


def _minimal(f):
    return fstlib.determinize(f.rmepsilon()).minimize()


def _union(fsts):
    out = None
    for f in fsts:
        out = f if out is None else out + f
    return _minimal(out)


def _total(f):
    if f.start() < 0:
        return math.inf
    d = fstlib.shortestdistance(f, reverse=True)
    return float(d[f.start()]) if f.start() < len(d) else math.inf


def _words(f, sym):
    out = {}
    stack = [(f.start(), '', 0.0)]
    while stack:
        state, word, cost = stack.pop()
        final = float(f.final(state))
        if math.isfinite(final):
            out[word] = min(out.get(word, math.inf), cost + final)
        for arc in f.arcs(state):
            stack.append((arc.nextstate, word + sym.find(arc.ilabel), cost + float(arc.weight)))
    return out


class FstOracle:
    """Exact directed scores T(x, y), pair distances K(x, y) and optimal common ancestors.

    The chains are never composed into one transducer: a weighted word language is pushed
    through one primitive at a time and determinized, so only reachable words remain. The
    union of the chains keeps the minimum cost of every word (the "+" of P).
    """

    def __init__(self, wgds=MAX_WGDS, capped=True, x2_gain=False):
        self.sym = medicc.create_symbol_table(MAX_CN, 'X')
        parts = medicc.create_copynumber_fst(symbol_table=self.sym, sep='X', enable_wgd=False,
                                             output_all=True)
        a = [parts['L_LOH'], parts['G']]
        if x2_gain:
            single = medicc.create_1step_x2_gain_fst(self.sym, capped=capped)
            a = a + [single] + a + [single] + a
        self.chains = [a + [_doubling(self.sym, capped), *a] * k for k in range(wgds + 1)]

    def language(self, words):
        return _union([fstlib.factory.from_string(w, final_weight=c, isymbols=self.sym,
                                                  osymbols=self.sym) for w, c in words.items()])

    def _push(self, words, reverse):
        out = []
        for chain in self.chains:
            f = words
            for p in (reversed(chain) if reverse else chain):
                f = _minimal((p * f).project('input') if reverse else (f * p).project('output'))
            out.append(f)
        return _union(out)

    def directed(self, x, y):
        return _total(self._push(self.language({x: 0}), False) * self.language({y: 0}))

    def kernel(self, x, y):
        return _total(self._push(self.language({x: 0}), True) * self._push(self.language({y: 0}), True))

    def optimum(self, a, b):
        """All minimum-cost common ancestors z of a and b, with cost T(z, a) + T(z, b)."""
        joint = self._push(self.language({a: 0}), True) * self._push(self.language({b: 0}), True)
        if not math.isfinite(_total(joint)):
            return {}
        best = fstlib.determinize(joint)
        best.prune(weight=0)
        return {w: int(c) for w, c in _words(best, self.sym).items()}


@pytest.fixture(scope='module')
def oracle():
    return FstOracle()


@pytest.fixture(scope='module')
def uncapped_oracle():
    return FstOracle(capped=False)


@pytest.fixture(scope='module')
def two_bin_oracle():
    """All 81 two-bin profiles with frozen directed and undirected oracle distances."""
    with np.load(DATA / 'two_bin_oracle.npz') as f:
        return f['words'].tolist(), f['directed'], f['undirected']


@pytest.fixture(scope='module')
def a_only_oracle():
    """Directed and undirected two-bin distances of A = L_LOH o G, computed by a literal
    DP over the primitives in objects/ancestral_parts.txt (no fstengine composition)."""
    words = [f"{a}{b}" for a in range(9) for b in range(9)]
    tokens = iter(pathlib.Path(PARTS_FILE).read_text().split())
    relations = {}
    for name in tokens:
        n, start, count = (int(next(tokens)) for _ in range(3))
        finals = np.array([int(next(tokens)) for _ in range(n)], dtype=float)
        finals[finals >= INF] = np.inf
        arcs = [tuple(int(next(tokens)) for _ in range(5)) for _ in range(count)]
        if name not in ('L_LOH', 'G'):
            continue
        by_labels = {}
        for source, a, b, cost, target in arcs:
            by_labels.setdefault((a, b), []).append((source, cost, target))
        matrix = np.full((len(words), len(words)), np.inf)
        for i, left in enumerate(words):
            for j, right in enumerate(words):
                costs = np.full(n, np.inf)
                costs[start] = 0
                for a, b in zip(left, right):
                    step = np.full(n, np.inf)
                    for source, cost, target in by_labels.get((int(a), int(b)), []):
                        step[target] = min(step[target], costs[source] + cost)
                    costs = step
                matrix[i, j] = min(costs + finals)
        relations[name] = matrix
    directed = np.min(relations['L_LOH'][:, :, None] + relations['G'][None, :, :], axis=1)
    undirected = np.min(directed[:, :, None] + directed[:, None, :], axis=0)
    return words, directed, undirected


def random_layout_pairs(n, seed, chromosomes=(1, 3), bins=(1, 3)):
    """n random profile pairs with a shared chromosome layout."""
    rng = random.Random(seed)
    pairs = []
    for _ in range(n):
        layout = [rng.randint(*bins) for _ in range(rng.randint(*chromosomes))]
        word = lambda: 'X'.join(''.join(rng.choice('012345678') for _ in range(k)) for k in layout)
        pairs.append((word(), word()))
    return pairs


# --- helpers for pipeline tests -------------------------------------------------------------

def branch_frame(parent, child, column='cn'):
    """Input DataFrame with the samples 'diploid' (parent) and 'sample' (child)."""
    rows = []
    for name, text in (('diploid', parent), ('sample', child)):
        for c, word in enumerate(text.split('X'), 1):
            for i, value in enumerate(word):
                rows.append((name, 'chr' + str(c), i * 10, i * 10 + 10, value))
    df = pd.DataFrame(rows, columns=['sample_id', 'chrom', 'start', 'end', column])
    df['chrom'] = medicc.tools.format_chromosomes(df['chrom'])
    return df.set_index(['sample_id', 'chrom', 'start', 'end']).sort_index()


def run_medicc2(*args):
    return subprocess.run([sys.executable, 'medicc2', *map(str, args)], capture_output=True, text=True,
                          cwd=ROOT, timeout=600, env={**os.environ, 'MPLBACKEND': 'Agg'})


def replay(frame, events, parent, child, column="cn"):
    """Apply the event rows of one branch to the parent profile; return the result."""
    current = frame.loc[parent, column].astype(int).copy()
    for event in events.reset_index().sort_values('event_order').itertuples():
        if event.type == 'wgd':
            current = np.minimum(2 * current, MAX_CN)
            continue
        chrom = current.index.get_level_values('chrom') == event.chrom
        start = current.index.get_level_values('start') >= event.start
        end = current.index.get_level_values('end') <= event.end
        inside = chrom & start & end
        if event.type == 'loss':
            current[inside] = np.maximum(current[inside] - 1, 0)
        elif event.type == 'gain_x2':
            current[inside] = np.minimum(MAX_CN, current[inside] * 2)
        else:
            current[inside] = np.where(current[inside] == 0, 0, current[inside] + 1)
    return current


# --- model parts and frozen answers ---------------------------------------------------------

def test_model_parts_file_is_well_formed():
    tokens = iter(pathlib.Path(PARTS_FILE).read_text().split())
    seen = set()
    for name in tokens:
        seen.add(name)
        states, start, count = (int(next(tokens)) for _ in range(3))
        assert states > 0 and 0 <= start < states
        [float(next(tokens)) for _ in range(states)]
        for _ in range(count):
            s, i, o, w, t = (int(next(tokens)) for _ in range(5))
            assert 0 <= s < states and 0 <= t < states and 0 <= i <= 9 and 0 <= o <= 9 and w >= 0
    assert {'L_LOH', 'G', 'A', 'AD', 'AD_UNCAPPED'} <= seen


def test_frozen_two_bin_answers_are_consistent(two_bin_oracle):
    words, directed, undirected = two_bin_oracle
    assert set(words) == {f"{a}{b}" for a in range(9) for b in range(9)}
    assert np.array_equal(undirected, undirected.T)
    assert np.all(np.diag(directed) == 0)
    assert np.isinf(directed[words.index('00'), words.index('11')])  # no gain from 0
    # K(x, y) = min_z T(z, x) + T(z, y), and every ancestor of two-bin words has two bins
    assert np.array_equal(undirected, np.min(directed[:, :, None] + directed[:, None, :], axis=0))


def test_oracle_examples(oracle):
    assert oracle.directed('1X1', '8X8') == 4  # 2 gains + 2 WGDs
    assert oracle.directed('22', '11') == 1    # one interval loss
    assert oracle.directed('2X2', '1X1') == 2  # X breaks intervals
    assert math.isinf(oracle.directed('0', '1'))
    assert oracle.kernel('0', '1') == 1
    assert oracle.optimum('11', '22') == {'11': 1, '22': 1}  # never the uncorrelated '12', '21'


# --- scores ---------------------------------------------------------------------------------

def test_two_bin_scores_match_frozen_oracle(two_bin_oracle):
    words, directed, undirected = two_bin_oracle
    with Model() as model:
        for i, x in enumerate(words):
            for j, y in enumerate(words):
                assert model.score(x, y, directed=True) == directed[i, j], (x, y)
                assert model.score(x, y) == undirected[i, j], (x, y)


def test_random_scores_match_fst_oracle(oracle):
    with Model() as model:
        for x, y in random_layout_pairs(150, seed=11):
            assert model.score(x, y, directed=True) == oracle.directed(x, y), (x, y)
            assert model.score(x, y) == oracle.kernel(x, y), (x, y)


def test_no_wgd_scores_match_a_only_oracle(a_only_oracle):
    words, directed, undirected = a_only_oracle
    with Model(ModelConfig(no_wgd=True)) as model:
        for i, x in enumerate(words):
            for j, y in enumerate(words):
                assert model.score(x, y, directed=True) == directed[i, j], (x, y)
                assert model.score(x, y) == undirected[i, j], (x, y)


UNCAPPED = ModelConfig(capped_wgd=False)


def test_uncapped_random_scores_match_fst_oracle(uncapped_oracle):
    with Model(UNCAPPED) as model:
        for x, y in random_layout_pairs(150, seed=11):
            assert model.score(x, y, directed=True) == uncapped_oracle.directed(x, y), (x, y)
            assert model.score(x, y) == uncapped_oracle.kernel(x, y), (x, y)


def test_uncapped_join_keeps_every_optimal_ancestor(uncapped_oracle):
    with Model(UNCAPPED) as model:
        for x, y in random_layout_pairs(25, seed=7, chromosomes=(1, 2), bins=(1, 2)):
            best = uncapped_oracle.optimum(x, y)
            if not best:
                continue
            left, right = model.string(x), model.string(y)
            joined = model.join(left, right)
            for z, cost in best.items():
                assert model.resolve(z, joined) == (z, cost), (x, y, z)
            for message in (joined, left, right):
                message.close()


def test_uncapped_branch_scores_match_fixed_count_oracle(a_only_oracle):
    words, no_wgd, _ = a_only_oracle
    # A WGD is only possible when every copy number is <= 4.
    inf_row = np.full(len(words), np.inf)
    after = [no_wgd[words.index(''.join(str(2 * int(c)) for c in word))] if max(word) <= '4' else inf_row
             for word in words]
    after = np.array(after)
    costs = [no_wgd]
    for _ in range(MAX_WGDS):
        costs.append(1 + np.min(costs[-1][:, :, None] + after[None, :, :], axis=1))
    best = np.min(costs, axis=0)
    fewest = np.argmin(costs, axis=0)
    with Model(UNCAPPED) as model:
        for i, parent in enumerate(words):
            for j, child in enumerate(words):
                count = fewest[i, j] if np.isfinite(best[i, j]) else None
                assert model.branch_score(parent, child) == (best[i, j], count), (parent, child)


@pytest.mark.parametrize('parent,child,capped,uncapped', [
    ('5', '8', (1, 1), (2, 1)),          # capped: 5 -> min(10, 8); uncapped: loss to 4, then WGD
    ('8', '8', (0, 0), (0, 0)),
    ('44', '88', (1, 1), (1, 1)),
    ('45', '88', (1, 1), (2, 1)),        # 5 blocks the WGD until it is lost to 4
    ('55', '88', (1, 1), (2, 1)),        # one loss spans both bins
    ('3', '8', (2, 1), (2, 1)),          # 3 -> 4 -> 8 (also capped: 3 -> 4 -> 8 ties 3 -> 6 -> 8)
    ('1X1', '8X8', (4, 2), (4, 2)),
])
def test_capped_and_uncapped_branch_score_examples(parent, child, capped, uncapped):
    with Model() as model:
        assert model.branch_score(parent, child) == capped
    with Model(UNCAPPED) as model:
        assert model.branch_score(parent, child) == uncapped


def test_uncapped_histories_double_only_up_to_four():
    pairs = [('5', '8'), ('45', '88'), ('1X1', '8X8'), ('3537', '8255'), ('8X1', '8X8')]
    pairs += random_layout_pairs(40, seed=17, chromosomes=(1, 3), bins=(1, 3))
    with Model(UNCAPPED) as model:
        for parent, child in pairs:
            score, count = model.branch_score(parent, child)
            if count is None:
                continue
            cost, stages = model.history(parent, child)
            assert cost == score
            current = parent
            for stage in stages:
                assert stage['before'] == current
                if stage['type'] == 'wgd':
                    assert max(stage['before'].replace('X', '0') or '0') <= '4', (parent, child, stage)
                    assert stage['after'] == ''.join(c if c == 'X' else str(2 * int(c))
                                                     for c in stage['before'])
                current = stage['after']
            assert current == child


def test_scores_survive_cache_clearing():
    pairs = random_layout_pairs(40, seed=3, chromosomes=(2, 4), bins=(2, 5))
    with Model() as model:
        first = [model.score(x, y) for x, y in pairs]
        model._finish_row()
        assert [model.score(x, y) for x, y in pairs] == first
        model.clear()
        assert [model.score(x, y) for x, y in pairs] == first
    with Model() as fresh:
        assert [fresh.score(x, y) for x, y in reversed(pairs)] == first[::-1]


def test_shortening_keeps_scores():
    assert pair(prepare('111X22'), prepare('122X44')) == ('11X2', '12X4')
    assert pair(prepare('1XX1'), prepare('2XX2')) == ('1XX1', '2XX2')
    with Model() as model:
        for x, y in random_layout_pairs(60, seed=5, chromosomes=(1, 3), bins=(2, 6)):
            short = pair(prepare(x), prepare(y))
            assert model.score(x, y) == model.score(*short), (x, y, short)
            assert model.score(x, y, directed=True) == model.score(*short, directed=True), (x, y, short)


def test_invalid_input_is_rejected():
    model = Model()
    with pytest.raises(ValueError, match='copy numbers'):
        model.score('19', '11')
    with pytest.raises(ValueError, match='layouts'):
        model.score('1X1', '11X')
    with pytest.raises(TypeError):
        Model('not a config')
    model.close()
    with pytest.raises(ValueError, match='Closed model'):
        model.score('1', '1')


# --- messages: join and resolve -------------------------------------------------------------

def test_join_keeps_every_optimal_ancestor(oracle):
    with Model() as model:
        for x, y in random_layout_pairs(25, seed=7, chromosomes=(1, 2), bins=(1, 2)):
            best = oracle.optimum(x, y)
            if not best:
                continue
            left, right = model.string(x), model.string(y)
            joined = model.join(left, right)
            for z, cost in best.items():
                assert model.resolve(z, joined) == (z, cost), (x, y, z)
            for message in (joined, left, right):
                message.close()


# --- branch scores and WGD counts -----------------------------------------------------------

def test_branch_scores_match_fixed_count_oracle(a_only_oracle):
    words, no_wgd, _ = a_only_oracle
    doubled = [words.index(''.join(str(min(8, 2 * int(c))) for c in word)) for word in words]
    # Extend each exact-k history by one WGD and one more loss/gain pass.
    costs = [no_wgd]
    for _ in range(MAX_WGDS):
        costs.append(1 + np.min(costs[-1][:, :, None] + no_wgd[doubled][None, :, :], axis=1))
    best = np.min(costs, axis=0)
    fewest = np.argmin(costs, axis=0)
    with Model() as model:
        for i, parent in enumerate(words):
            for j, child in enumerate(words):
                count = fewest[i, j] if np.isfinite(best[i, j]) else None
                assert model.branch_score(parent, child) == (best[i, j], count), (parent, child)


@pytest.mark.parametrize('parent,child,expected', [
    ('1', '2', (1, 0)),            # a gain ties a doubling: the fewest WGDs win
    ('1X1', '2X2', (1, 1)),
    ('2X2', '8X8', (2, 2)),
    ('3537', '8255', (8, 1)),
    ('101', '000', (1, 0)),        # one loss spans the zero
    ('0', '1', (math.inf, None)),
])
def test_branch_score_examples(parent, child, expected):
    with Model() as model:
        assert model.branch_score(parent, child) == expected
        assert model.score(parent, child, directed=True) == expected[0]
    with Model(ModelConfig(no_wgd=True)) as model:
        assert model.branch_score(parent, child)[1] in (0, None)


def test_default_wgds_on_internal_and_terminal_edges():
    parent = '1X1X1X1'
    frames = [branch_frame(parent, parent).rename(index={'sample': 'anchor'})]
    for name, profile in [('leaf2', '2X2X2X2'), ('leaf8', '8X8X8X8')]:
        frames.append(branch_frame(parent, profile).loc[['sample']].rename(index={'sample': name}))
    tree = Phylo.read(io.StringIO('(diploid:0,(anchor:0,(leaf2:0,leaf8:0)internal_2:0)internal_1:0);'),
                      'newick')
    result = medicc.main(pd.concat(frames).sort_index(), medicc.io.read_fst(), input_tree=tree,
                         allele_columns=['cn'])
    assert result[5] is None
    assert result[3].branch_wgd_counts == {
        ('diploid', 'internal_1'): 0, ('internal_1', 'anchor'): 0,
        ('internal_1', 'internal_2'): 1, ('internal_2', 'leaf2'): 0, ('internal_2', 'leaf8'): 2}


# --- histories and events -------------------------------------------------------------------

@pytest.mark.parametrize('no_wgd', [False, True])
def test_histories_are_continuous_and_reuse_branch_scores(no_wgd):
    config = ModelConfig(no_wgd=no_wgd)
    pairs = [('1', '2'), ('1X1', '2X2'), ('2X2', '8X8'), ('1XX2X', '2XX4X'), ('', '')]
    pairs += random_layout_pairs(30, seed=13, chromosomes=(1, 3), bins=(1, 3))
    with Model(config) as model:
        for parent, child in pairs:
            score, count = model.branch_score(parent, child)
            if count is None:
                with pytest.raises(RuntimeError):
                    model.history(parent, child)
                continue
            cost, stages = model.history(parent, child)
            assert cost == score
            assert [s['type'] for s in stages] == ['loss', 'gain'] + ['wgd', 'loss', 'gain'] * count
            current = parent
            for stage in stages:
                assert stage['before'] == current
                current = stage['after']
            assert current == child
            assert model.history(parent, child, branch_score=(score, count)) == (cost, stages)


def test_history_rejects_inconsistent_branch_scores():
    with Model() as model:
        for bad in [(0, 0), (3, 1), (float('nan'), 1)]:
            with pytest.raises(RuntimeError):
                model.history('1X1', '2X2', branch_score=bad)
        with pytest.raises(RuntimeError, match='No finite directed history'):
            model.history('0', '1', branch_score=model.branch_score('0', '1'))
    with Model(ModelConfig(no_wgd=True)) as model:
        with pytest.raises(RuntimeError, match='WGD count'):
            model.history('1X1', '2X2', branch_score=(1, 1))


def test_events_replay_and_count_equals_branch_length():
    pairs = [('13', '47'), ('213', '000'), ('101', '202'), ('2X2X2X2', '8X8X8X8'), ('0X11', '0X11')]
    pairs += [(''.join(random.Random(i).choice('12345678') for _ in range(3)),
               ''.join(random.Random(-i).choice('012345678') for _ in range(3))) for i in range(25)]
    for config in (ModelConfig(), ModelConfig(no_wgd=True)):
        with Model(config) as model:
            scored = [(p, c, *model.branch_score(p, c)) for p, c in pairs]
        for parent, child, score, count in scored:
            if count is None:
                continue
            frame = branch_frame(parent, child)
            tree = Phylo.read(io.StringIO(f"(diploid:0,sample:{score});"), 'newick')
            _, events = medicc.event_reconstruction.calculate_all_cn_events(
                tree, frame, ['cn'], model_config=config)
            assert len(events) == score, (parent, child)
            assert (events['type'] == 'wgd').sum() == count, (parent, child)
            result = replay(frame, events[events.index.get_level_values('sample_id') == 'sample'],
                            'diploid', 'sample')
            assert list(result) == list(frame.loc['sample', 'cn'].astype(int)), (parent, child)


def test_events_of_a_fixed_tree():
    frame = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    tree = medicc.io.import_tree(DATA / 'meso5.new')
    _, _, _, tree, output_df, events = medicc.main(frame, medicc.io.read_fst(), input_tree=tree,
                                                   reconstruct_events=True)
    assert len(events) == tree.total_branch_length() == 67
    branches = events.index.get_level_values('sample_id')
    for (_, child), count in tree.branch_wgd_counts.items():
        assert ((branches == child) & (events['type'] == 'wgd')).sum() == count
    for clade in tree.find_clades():
        if clade.name not in (None, 'diploid'):
            assert (branches == clade.name).sum() == clade.branch_length
    assert {'is_gain', 'is_loss', 'is_wgd', 'is_normal', 'is_clonal'} <= set(output_df.columns)


def test_events_need_the_built_in_model():
    frame = branch_frame('1', '2')
    fst = medicc.io.read_fst(user_fst=ROOT / 'medicc' / 'objects' / 'wgd_asymm.fst')
    with pytest.raises(medicc.core.MEDICCError, match='custom FST'):
        medicc.main(frame, fst, allele_columns=['cn'], reconstruct_events=True)


def test_overlap_events_keeps_every_wgd():
    pytest.importorskip('pyranges')
    frame = branch_frame('2X2', '8X8')
    tree = Phylo.read(io.StringIO('(diploid:0,sample:2);'), 'newick')
    _, events = medicc.event_reconstruction.calculate_all_cn_events(tree, frame, ['cn'])
    overlaps = medicc.event_reconstruction.overlap_events(events_df=events, alleles=['cn'],
                                                          regions_bed='none')
    assert (overlaps['name'] == 'WGD').sum() == 2


# --- scheduler, ancestors and the pipeline --------------------------------------------------

def test_scheduler_is_independent_of_cores():
    samples = {'b': '22X1', 'a': '11X1', 'c': '21X3'}
    one = pairwise_distances(samples, ModelConfig(), n_cores=1)
    two = pairwise_distances(samples, ModelConfig(), n_cores=2)
    pd.testing.assert_frame_equal(one, two)
    assert list(one.index) == ['b', 'a', 'c'] and one.loc['b', 'a'] == 1
    children = {'r': ['a', 'b']}
    leaves = {'a': '11X1', 'b': '22X1'}
    results = [reconstruct(children, leaves, 'r', '11X1', ModelConfig(), n_cores=n) for n in (1, 2)]
    assert results[0] == results[1] == {'a': '11X1', 'b': '22X1', 'r': '11X1'}


@pytest.mark.parametrize('capped', [True, False])
def test_unit_and_segmental_models_do_not_share_bounds(capped):
    # Frozen reference scores. Exercise both cache orders, including
    # a two-WGD optimum and a directed transition blocked by LOH.
    for segmental in [False, True, False]:
        cfg = ModelConfig(x2_gain=segmental, capped_wgd=capped)
        with Model(cfg) as model:
            assert model.score('11111211', '11488811') == (3 if segmental else 6)
            assert model.branch_score('223X133', '788X733') == (7 if capped else 8, 0 if segmental else 2)
            assert model.score('228408', '658318') == ((4 if capped else 5) if segmental else 6)
            assert model.branch_score('228408', '658318') == (math.inf, None)
            assert model.score('222222222', '488117733') == (5 if segmental else 7)


def test_segmental_pairwise_split_rows():
    # Non-divisible ranges, repeated profiles and a fragmented row in
    # the middle. Job order must not affect sample order or distances.
    samples = {f's{i}': f'{i % 3 + 1}11X{i % 2 + 1}' for i in range(55)}
    samples['s4'] = '121X1'
    config = ModelConfig(x2_gain=True)
    one = pairwise_distances(samples, config, n_cores=1)
    many = pairwise_distances(samples, config, n_cores=3)
    assert list(many.index) == list(many.columns) == list(samples)
    pd.testing.assert_frame_equal(one, many)


@pytest.mark.parametrize("capped", [True, False])
@pytest.mark.parametrize("no_wgd", [True, False])
@pytest.mark.parametrize("x2_gain", [False, True])
def test_matrix_matches_independent_scores(capped, no_wgd, x2_gain):
    # Offset breakpoints, shared zeros, repeated chromosomes and empty
    # pieces exercise the run merge and reuse across different genomes.
    blocks = ['1110011122', '1120011122', '2240044221', '2280044411',
              '3300002222', '0000000000', '2220022222']
    samples = {f's{i}': f'X{x}XX{blocks[i % 3]}X' for i, x in enumerate(blocks * 2)}
    config = ModelConfig(x2_gain=x2_gain, capped_wgd=capped, no_wgd=no_wgd)
    expected = pd.DataFrame(0.0, index=list(samples), columns=list(samples))
    with Model(config) as model:
        for i, x in enumerate(samples.values()):
            for j, y in enumerate(samples.values()):
                if i < j:
                    expected.iat[i, j] = expected.iat[j, i] = model.score(x, y)
    for workers in (1, 4):
        actual = pairwise_distances(samples, config, n_cores=workers)
        pd.testing.assert_frame_equal(actual, expected, check_exact=True)


@pytest.mark.parametrize("words", [[], [''], ['', ''], ['XXX', 'XXX']])
def test_segmental_empty_matrix_inputs(words):
    samples = {str(i): word for i, word in enumerate(words)}
    result = pairwise_distances(samples, ModelConfig(x2_gain=True), n_cores=2)
    assert result.shape == (len(words), len(words))
    assert not result.values.any()


@pytest.mark.parametrize("bad", ['2X1X', '21X', '2X9', '2X\0'])
def test_segmental_matrix_rejects_misaligned_or_invalid_input(bad):
    with pytest.raises(ValueError):
        pairwise_distances({'a': '1X2', 'b': bad}, ModelConfig(x2_gain=True), n_cores=3)


def test_read_fst_selects_the_model():
    assert medicc.io.read_fst() == ModelConfig()
    assert medicc.io.read_fst(no_wgd=True, total_copy_numbers=True) == ModelConfig(True, True)
    assert medicc.io.read_fst(capped_wgd=False) == ModelConfig(capped_wgd=False)
    assert isinstance(medicc.io.read_fst(user_fst=ROOT / 'medicc' / 'objects' / 'wgd_asymm.fst'), fstlib.Fst)


def test_main_on_a_fixed_tree_is_independent_of_cores():
    frame = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    results = []
    for n_cores in (1, 2):
        tree = medicc.io.import_tree(DATA / 'meso5.new')
        _, _, _, final_tree, output_df, _ = medicc.main(frame, medicc.io.read_fst(), input_tree=tree,
                                                        n_cores=n_cores)
        assert final_tree.total_branch_length() == 67
        results.append((output_df, {c.name: c.branch_length for c in final_tree.find_clades()}))
    pd.testing.assert_frame_equal(results[0][0], results[1][0])
    assert results[0][1] == results[1][1]


def test_bootstrap_needs_five_runs_and_uses_the_given_model():
    frame = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    with pytest.raises(medicc.core.MEDICCError, match='at least 5'):
        medicc.bootstrap.run_bootstrap(frame, N_bootstrap=4, show_progress=False)
    tree = medicc.io.import_tree(DATA / 'meso5.new')
    trees, support = medicc.bootstrap.run_bootstrap(
        frame, original_tree=tree, N_bootstrap=5, show_progress=False, n_cores=2,
        fst=ModelConfig(no_wgd=True), tree_method='nj', seed=1)
    assert trees['count'].sum() == 5 and support is not None


# --- command line and plots -----------------------------------------------------------------

def test_cli_default_branch_wgds(tmp_path):
    frame = branch_frame('2X2X2X2', '8X8X8X8').rename(index={'diploid': 'matched_normal'})
    source = tmp_path / 'case.tsv'
    frame.to_csv(source, sep='\t')
    for flags, expected in (([], 2), (['--events'], 2), (['--no-wgd'], 0)):
        out = tmp_path / ('default' if not flags else flags[0][2:])
        run = run_medicc2(source, out, '-a', 'cn', '--total-copy-numbers', '--normal-name',
                          'matched_normal', '--no-plot-tree', '--plot', 'none', *flags)
        assert run.returncode == 0, run.stderr
        counts = pd.read_csv(out / 'case_branch_wgds.tsv', sep='\t')
        assert counts.to_dict('records') == [
            {'parent': 'matched_normal', 'child': 'sample', 'wgd_count': expected}]
        events_file = out / 'case_copynumber_events_df.tsv'
        assert events_file.exists() == ('--events' in flags)
        if events_file.exists():
            assert pd.read_csv(events_file, sep='\t')['type'].eq('wgd').sum() == expected
        summary = pd.read_csv(out / 'case_summary.tsv', sep='\t', header=None, index_col=0)[1]
        assert summary['wgd_status'] == ('WGD on branch sample (2 WGDs)' if expected else 'no WGD')


def test_cli_no_cap_wgd_flag(tmp_path):
    # 55 -> 88: capped, one WGD (5 -> min(10, 8)); uncapped, one loss to 44 first, then one WGD.
    frame = branch_frame('55', '88').rename(index={'diploid': 'matched_normal'})
    source = tmp_path / 'case.tsv'
    frame.to_csv(source, sep='\t')
    for flags, expected in (((), 1), (('--no-cap-wgd',), 2)):
        out = tmp_path / f'out{expected}'
        run = run_medicc2(source, out, '-a', 'cn', '--total-copy-numbers', '--normal-name',
                          'matched_normal', '--no-plot-tree', '--plot', 'none', '--events', *flags)
        assert run.returncode == 0, run.stderr
        summary = pd.read_csv(out / 'case_summary.tsv', sep='\t', header=None, index_col=0)[1]
        assert float(summary['tree_length']) == expected
        events = pd.read_csv(out / 'case_copynumber_events_df.tsv', sep='\t')
        assert len(events) == expected and events['type'].eq('wgd').sum() == 1


def test_cli_rejects_events_with_a_custom_fst(tmp_path):
    source = tmp_path / 'case.tsv'
    branch_frame('1', '2').to_csv(source, sep='\t')
    run = run_medicc2(source, tmp_path / 'out', '-a', 'cn', '--total-copy-numbers', '--events',
                      '--fst', ROOT / 'medicc' / 'objects' / 'wgd_asymm.fst')
    assert run.returncode != 0 and '--events cannot be combined with --fst' in run.stderr


def test_plot_tree_marks_branch_wgds():
    import matplotlib
    matplotlib.use('Agg')
    tree = Phylo.read(io.StringIO('(diploid:0,(anchor:0,(leaf2:0,leaf8:2)internal_2:1)internal_1:0);'),
                      'newick')
    tree.branch_wgd_counts = {('diploid', 'internal_1'): 0, ('internal_1', 'anchor'): 0,
                              ('internal_1', 'internal_2'): 1, ('internal_2', 'leaf2'): 0,
                              ('internal_2', 'leaf8'): 2}

    def badges(**kwargs):
        fig = medicc.plot.plot_tree(tree, **kwargs)
        return sorted(t.get_text() for t in fig.axes[0].texts if 'WGD' in t.get_text())

    assert badges() == ['2×WGD', 'WGD']
    assert badges(show_wgds=False) == []
    assert badges(wgd_counts={('internal_1', 'anchor'): 1}) == ['WGD']


def test_cli_plot_wgd_only_changes_plots(tmp_path):
    frame = branch_frame('2X2X2X2', '8X8X8X8').rename(index={'diploid': 'matched_normal'})
    source = tmp_path / 'case.tsv'
    frame.to_csv(source, sep='\t')
    outputs = {}
    for value in ('true', 'false'):
        out = tmp_path / value
        run = run_medicc2(source, out, '-a', 'cn', '--total-copy-numbers', '--normal-name',
                          'matched_normal', '--plot', 'none', '--events', '--plot-wgd', value)
        assert run.returncode == 0, run.stderr
        outputs[value] = {f.name: f.read_bytes() for f in out.iterdir() if f.suffix != '.png'}
        assert (out / 'case_final_tree.png').exists()
    assert outputs['true'] == outputs['false']
    run = run_medicc2(source, tmp_path / 'bad', '-a', 'cn', '--total-copy-numbers', '--plot-wgd', 'maybe')
    assert run.returncode != 0 and '--plot-wgd' in run.stderr


@pytest.mark.parametrize('capped', [True, False])
def test_passes_oracle(capped):
    # Determinize only the acyclic language after pushing the current
    # profiles through each primitive. Never compose the whole model.
    oracle = FstOracle(capped=capped, x2_gain=True)
    with Model(ModelConfig(x2_gain=True, capped_wgd=capped)) as model:
        for x, y in random_layout_pairs(14, 59, chromosomes=(1, 1), bins=(1, 2)):
            assert model.score(x, y, directed=True) == oracle.directed(x, y), (x, y)
            assert model.score(x, y) == oracle.kernel(x, y), (x, y)
            optima = oracle.optimum(x, y)
            l, r = model.string(x), model.string(y)
            joined = model.join(l, r)
            assert joined.offset == min(optima.values())
            for z, cost in optima.items():
                assert model.resolve(z, joined) == (z, cost)
            joined.close()
            l.close()
            r.close()


@pytest.mark.parametrize("capped", [True, False])
def test_passes_pair_bounds(capped):
    # Exercise the multi-bin score-only path against the literal OpenFST
    # chains. Include LOH runs at the cut, saturating doublings and a
    # separator that requires both chromosomes to use the same WGD choice.
    oracle = FstOracle(capped=capped, x2_gain=True)
    with Model(ModelConfig(x2_gain=True, capped_wgd=capped)) as model:
        for x, y in [('063', '734'), ('708', '870'), ('005', '060'),
                     ('3820', '2083'), ('111X4', '747X8'), ('343X0', '808X1')]:
            expected = oracle.kernel(x, y)
            assert model.score(x, y) == expected
            assert model.score(y, x) == expected
            model.clear()
            assert model.score(x[::-1], y[::-1]) == expected


@pytest.mark.parametrize("capped", [True, False])
def test_passes_reconsider_wgd_choices(capped):
    # Different chromosomes favour different WGD counts. The whole
    # genome has to use one choice, even with partly cached scores.
    oracle = FstOracle(capped=capped, x2_gain=True)
    parts = [('4', '1'), ('21', '48'), ('02', '60'), ('1', '4')]
    x, y = ('X'.join(arm) for arm in zip(*parts))
    expected = oracle.kernel(x, y)
    with Model(ModelConfig(x2_gain=True, capped_wgd=capped)) as model:
        assert model.score(x, y) == expected
        for offset in range(2):
            model.clear()
            for left, right in parts[offset::2]:
                model.score(left, right)
            assert model.score(y, x) == expected
            assert model.score(x[::-1], y[::-1]) == expected


def test_passes_treebench_chromosome():
    # A compressed chromosome from the 250-tip Poisson(3) simulation.
    # Only local events are enabled. Repeating bins changes no cost.
    with Model(ModelConfig(x2_gain=True, no_wgd=True)) as model:
        x, y = '111111111', '231313232'
        assert model.score(x, y) == 6
        assert model.score(x[::-1], y[::-1]) == 6
        assert model.score(x * 2, ''.join(c * 2 for c in y)) == 6
        assert model.score(x + 'X' + y, y + 'X' + x) == 12


@pytest.mark.parametrize('capped', [True, False])
def test_passes_repeated_columns_preserve_parent_breakpoints(capped):
    # The two observed children are constant inside this run. The parent
    # can still change at any of thirteen positions in an optimal history.
    with Model(ModelConfig(x2_gain=True, capped_wgd=capped, no_wgd=True)) as model:
        left = model.string('2' + '1' * 12 + '24')
        right = model.string('4' + '2' * 12 + '32')
        joined = model.join(left, right)
        assert joined.offset == 3
        for i in range(13):
            parent = '2' + '1' * i + '2' * (12 - i) + '32'
            assert model.resolve(parent, joined) == (parent, 3)
        joined.close()
        left.close()
        right.close()


@pytest.mark.parametrize('capped', [True, False])
@pytest.mark.parametrize('parent, left, right, wgds', [
    ('X1XX1X1X1X5X', 'X2XX2X2X2X8X', 'X2XX2X2X2X7X', 1),
    ('X1XX1X1X1X1X', 'X4XX4X4X4X4X', 'X4XX4X4X4X3X', 2),
])
def test_passes_resolve_doubled_parent(capped, parent, left, right, wgds):
    # The last chromosome admits two tied words. The other chromosomes
    # force a genome-wide WGD count. Without capping, 5 must first lose
    # one copy before doubling to 8, even though the other pieces match.
    with Model(ModelConfig(x2_gain=True, capped_wgd=capped)) as model:
        l, r = model.string(left), model.string(right)
        child = model.join(l, r)
        assert child.offset == 1
        score = wgds + int(not capped and '5' in parent)
        assert model.branch_score(parent, left) == (score, wgds)
        assert model.resolve(parent, child) == (left, score + child.offset)
        for msg in (child, l, r):
            msg.close()


def test_passes_resolve_unreachable_zero():
    # The second child has lost the last bin. A common ancestor must
    # retain it to also explain the first child, so it cannot be reached
    # from that second profile by any number of doublings.
    with Model(ModelConfig(x2_gain=True)) as model:
        l, r = model.string('12X28X'), model.string('11X40X')
        child = model.join(l, r)
        assert child.offset == 6
        with pytest.raises(RuntimeError, match='No reachable child'):
            model.resolve('11X40X', child)
        assert model.resolve('12X28X', child) == ('12X22X', 12)
        for msg in (child, l, r):
            msg.close()


def test_passes_one_event_repeated_columns():
    # A single gain or loss over the entire run gives two tied ancestors.
    # An interior breakpoint needs a second event.
    with Model(ModelConfig(x2_gain=True, no_wgd=True)) as model:
        x, y = '1' * 24, '2' * 24
        l, r = model.string(x), model.string(y)
        child = model.join(l, r)
        assert child.offset == 1
        assert model.resolve(x, child) == (x, 1)
        assert model.resolve(y, child) == (y, 1)
        assert model.resolve(x[:12] + y[12:], child)[1] == 2
        for msg in (child, l, r):
            msg.close()


def test_passes_treebench_high_rate_histories():
    # Allele B, chromosome 1 of leaf_167 in the 250-tip Poisson(8) run.
    # Forced scores include the genome-wide charge for each doubling.
    y = '202123212023202468686865687867676'
    x = '1' * len(y)
    with Model(ModelConfig(x2_gain=True)) as model:
        assert model.branch_score(x, y) == (18, 0)
        for n, score in enumerate([18, 18, 19]):
            cost, path = model.history(x, y, branch_score=(score, n))
            assert cost == score
            assert sum(step['type'] == 'wgd' for step in path) == n
            previous = x
            for step in path:
                assert step['before'] == previous
                previous = step['after']
            assert previous == y


@pytest.mark.parametrize("capped,x,y,parents", [
    (False, "00084772", "44405461", ("11113661", "11113672", "11124772")),
    (True, "22277361X", "55547008X", ("33336112X", "33347222X", "33358112X", "33358222X")),
])
def test_passes_reverse_bound_preserves_ties(capped, x, y, parents):
    # The unrestricted forward solver enumerated these optimal parents
    # with a budget of eight local events. Include repeated
    # observations, simultaneous losses and a trailing separator.
    with Model(ModelConfig(x2_gain=True, capped_wgd=capped, no_wgd=True)) as model:
        left, right = model.string(x), model.string(y)
        joined = model.join(left, right)
        assert joined.offset == 8
        for parent in parents:
            assert model.resolve(parent, joined) == (parent, 8)
        joined.close()
        left.close()
        right.close()


@pytest.mark.parametrize("capped,x,y,cost,parents", [
    (True, "4318268", "5255254", 7, ("2214134", "2225244", "3325244", "3336354")),
    (False, "4082756", "0886323", 8, ("1132323", "1243323")),
])
def test_passes_reverse_bound_with_one_wgd(capped, x, y, cost, parents):
    # Ten independent 2/1 chromosomes force a WGD on the first arm.
    # The forward search without a one-WGD reverse bound found these ties.
    # Swapping the children places the extra block on the other arm.
    with Model(ModelConfig(x2_gain=True, capped_wgd=capped)) as model:
        a, b = x + 'X2' * 10, y + 'X1' * 10
        for first, second in [(a, b), (b, a)]:
            model.clear()
            left, right = model.string(first), model.string(second)
            joined = model.join(left, right)
            assert joined.offset == cost
            for prefix in parents:
                parent = prefix + 'X1' * 10
                assert model.resolve(parent, joined) == (parent, cost)
            assert model.resolve('1' * len(x) + 'X1' * 10, joined)[1] > cost
            for message in (joined, left, right):
                message.close()


def test_passes_fixed_join_rejects_apparent_wgd_ties():
    # An independent three-bin interval oracle gives costs 3 + 6 + 7
    # without WGD. Every other WGD choice costs at least 17, even though
    # some lower bounds initially tie. All 6 * 4 * 2 parents must survive.
    with Model(ModelConfig(x2_gain=True)) as model:
        left, right = model.string('855X218X260'), model.string('548X240X418')
        joined = model.join(left, right)
        assert joined.offset == 16
        for a in ('524', '525', '544', '545', '555', '655'):
            for b in ('211', '212', '221', '222'):
                for c in ('412', '422'):
                    parent = f'{a}X{b}X{c}'
                    assert model.resolve(parent, joined) == (parent, 16)
        for message in (joined, left, right):
            message.close()


def test_passes_fixed_join_keeps_wgd_ties_and_columns():
    # The first two parents use one WGD on the right. The other four
    # use none. Shared zeros and repeated bins must survive scalar pruning.
    with Model(ModelConfig(x2_gain=True)) as model:
        a, b = 'X2X3X7X6XX00110X1X1X', 'X4X4X8X6XX00000X0X0X'
        left, right = model.string(a), model.string(b)
        joined = model.join(left, right)
        assert joined.offset == model.score(a, b) == 6
        for prefix in ('2X2X7X3', '2X3X7X3', '2X3X7X6', '2X3X8X6', '2X4X7X6', '2X4X8X6'):
            parent = 'X' + prefix + 'XX00110X1X1X'
            assert model.resolve(parent, joined) == (parent, 6)
        assert model.resolve('X2X2X8X6XX00110X1X1X', joined)[1] > 6
        for message in (joined, left, right):
            message.close()


def test_passes_pair_plateaus_and_common_zeros():
    # The original unrestricted pair search found 10 events for this
    # Poisson(5) chromosome. Insert shared zeros within and between runs.
    x, y = '12333334343435554222', '33343433333336466323'
    with Model(ModelConfig(x2_gain=True, no_wgd=True)) as model:
        assert model.score(x, y) == 10
        model.clear()
        assert model.score('0'.join(x), '0'.join(y)) == 10
        model.clear()
        assert model.score(y[::-1] + 'X0', x[::-1] + 'X0') == 10


def test_passes_pair_two_wgd_proof():
    # The earlier exact search scored this Poisson(8) chromosome at 10
    # local events with two WGDs on the left and none on the right.
    # Each independent 4/1 chromosome costs at least one local event for
    # every other WGD choice, so 13 of them force that combination.
    x = '00246422244455' + 'X4' * 13
    y = '32222223223223' + 'X1' * 13
    with Model(ModelConfig(x2_gain=True)) as model:
        assert model.score(x, y) == 12
        model.clear()
        assert model.score(y[::-1], x[::-1]) == 12


def test_passes_pair_dense_loss_bound():
    # The original exhaustive solver needed 11 local events at (0, 2).
    # Independent 1/4 chromosomes force that WGD choice. Exercise the
    # opposite scan direction and the free-parent rule for shared zeros.
    a, b = '111200011322222', '535556551110424'
    with Model(ModelConfig(x2_gain=True)) as model:
        for x, y in [(a, b), (a[::-1], b[::-1]), ('0'.join(a), '0'.join(b))]:
            model.clear()
            assert model.score(x + 'X1' * 18, y + 'X4' * 18) == 13


def test_passes_linked_chromosomes():
    # The first join ties (0, 0) and (0, 1) WGDs. The six optimal
    # profiles are not closed under recombination at X. Enumerating
    # one-bin costs at each fixed WGD count gives six parent ties too.
    with Model(ModelConfig(x2_gain=True)) as model:
        x, y, z = [model.string(word) for word in ('2X3X7X6', '4X4X8X6', '8X8X1X1')]
        child = model.join(x, y)
        parent = model.join(child, z)
        assert child.offset == 3 and parent.offset == 12
        for word in ('2X2X7X3', '2X3X7X3', '2X3X7X6', '2X3X8X6', '2X4X7X6', '2X4X8X6'):
            assert model.resolve(word, child) == (word, 3)
        assert model.resolve('2X2X8X6', child)[1] > 3
        for a in '12':
            for b in '123':
                word = f'2X4X{a}X{b}'
                assert model.resolve(word, parent) == (word, 12)
        for message in (parent, child, x, y, z):
            message.close()


def test_passes_intervals():
    s = medicc.create_symbol_table(8, 'X')
    one = medicc.create_1step_x2_gain_fst(s)

    def score(a, b):
        def f(w):
            return fstlib.factory.from_string(w, isymbols=s, osymbols=s)
        return _total(f(a) * one * f(b))
    assert score('21212', '41414') == 3
    assert score('202', '404') == 1
    assert score('2X2', '4X4') == 2
    assert score('2', '8') == math.inf
    assert score('0', '1') == math.inf
    assert score('484', '888') == 1


@pytest.mark.parametrize('x,y,d', [
    ('11111', '18681', 4), ('111', '151', 3), ('1111', '7368', 6),
    ('181', '888', 4), ('4X4', '8X8', 2), ('101', '404', 2),
    ('11X11', '11X17', 4), ('0', '1', math.inf), ('1111', '1111', 0)])
def test_passes_no_wgd(x, y, d):
    with Model(ModelConfig(x2_gain=True, no_wgd=True)) as m:
        assert m.score(x, y, directed=True) == d
        if d < math.inf:
            assert m.history(x, y)[0] == d


def test_passes_events(tmp_path):
    cfg = ModelConfig(x2_gain=True)
    with Model(cfg) as m:
        for x, y, d, k in [('11111','18681',4,0), ('11X11','11X17',4,0),
                            ('1X1','2X2',1,1), ('1X1X1','4X4X4',2,2)]:
            assert m.branch_score(x, y) == (d, k)
            frame = branch_frame(x, y)
            tree = Phylo.read(io.StringIO(f'(diploid:0,sample:{d});'), 'newick')
            _, events = medicc.event_reconstruction.calculate_all_cn_events(tree, frame, ['cn'], model_config=cfg)
            assert len(events) == d and (events.type == 'wgd').sum() == k
            assert list(replay(frame, events, 'diploid', 'sample')) == list(map(int, y.replace('X', '')))


def test_passes_stage_sweep():
    # The long no-WGD scorer uses a different elimination order from
    # traceback. Check both against the same fixed input and event count.
    with Model(ModelConfig(x2_gain=True, no_wgd=True)) as m:
        for y in ('18681212', '20202848', '122121873', '73680101', '81828282'):
            x = '1' * len(y)
            score = m.score(x, y, directed=True)
            assert m.history(x, y, branch_score=(score, 0))[0] == score


def test_passes_bridge_intervals():
    intervals = medicc.event_reconstruction._x2_intervals
    assert list(intervals([4, 8, 0, 3, 1, 2], [8, 8, 0, 6, 1, 4])) == [(0, 4), (5, 6)]
    assert list(intervals([4, 8, 3], [8, 8, 6], capped=False)) == [(0, 1), (2, 3)]
    with pytest.raises(medicc.event_reconstruction.MEDICCEventReconstructionError):
        list(intervals([1], [4]))


@pytest.mark.parametrize('x2_gain', [False, True])
def test_join_independent_ties_and_empty_chromosomes(x2_gain):
    # With WGDs disabled, two independent 1 vs 2 differences give four
    # optimal ancestors. The middle chromosome and all Xs must be preserved.
    with Model(ModelConfig(x2_gain=x2_gain, no_wgd=True)) as model:
        left = model.string('X1XX2X1X')
        right = model.string('X2XX2X2X')
        tied = model.join(left, right)
        assert tied.offset == 2
        for a in '12':
            for b in '12':
                profile = f'X{a}XX2X{b}X'
                assert model.resolve(profile, tied) == (profile, 2)
        assert model.resolve('X1XX1X1X', tied)[1] > 2
        # A singleton child agreeing with a tied child fixes the parent.
        chosen = model.join(tied, right)
        assert model.resolve('X2XX2X2X', chosen) == ('X2XX2X2X', 2)
        assert model.resolve('X1XX2X1X', chosen)[1] > 2
        for message in (chosen, tied, left, right):
            message.close()


def test_aligned_profiles_and_segment_validation(tmp_path):
    path = tmp_path / 'segments.tsv'
    rows = [('sample_id', 'chrom', 'start', 'end', 'cn_a', 'cn_b')]
    for sample in ['b', 'a', 'diploid']:
        for i, chrom in enumerate(['chrX', 'chrom_10', '02', 'chr2']):
            rows.append((sample, chrom, i, i + 1, i if sample != 'diploid' else 1, 1))
    path.write_text(''.join('\t'.join(map(str, row)) + '\n' for row in rows))
    df = medicc.io.read_and_parse_input_data(path)
    medicc.io.validate_input(df)
    expected = {'a': '23|1|0|11|1|1', 'b': '23|1|0|11|1|1', 'diploid': '11|1|1|11|1|1'}
    profiles = medicc.create_cn_str_dict(df, separator='|')
    assert list(profiles) == list(expected) and profiles == expected
    assert medicc.create_cn_str_dict(df.cn_a)['b'] == '23X1X0'
    # Unused categorical chromosomes keep their empty groups.
    missing = df[df.index.get_level_values('chrom') != 'chr10']
    assert medicc.create_cn_str_dict(missing)['a'] == '23XX0X11XX1'
    # Equal row counts alone are insufficient to establish alignment.
    bad = df.reset_index()
    bad.loc[0, 'end'] += 2
    with pytest.raises(medicc.io.MEDICCIOError, match='different segments'):
        medicc.io.validate_input(bad.set_index(df.index.names))
    with pytest.raises(medicc.io.MEDICCIOError, match='different segments'):
        medicc.io.validate_input(df.iloc[1:])
