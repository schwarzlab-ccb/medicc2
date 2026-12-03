"""Tests of the NNI topology refinement (medicc.nni and --nni-mode)."""
import io
import os
import pathlib
import subprocess
import sys

import pandas as pd
import pytest
from Bio import Phylo

import medicc
from medicc.nni import nni_neighbours, nni_search, topology_key

ROOT = pathlib.Path(__file__).parent.parent.absolute()
DATA = pathlib.Path(__file__).parent / 'test_data'

# meso5 with shuffled leaves: tree length 98; NNI recovers the topology of meso5.new (67)
BAD_TREE = "(diploid,((leaf_1,(leaf_3,leaf_0)internal_4)internal_2,(leaf_4,leaf_2)internal_3)internal_1);"


def newick(text):
    return Phylo.read(io.StringIO(text), 'newick')


def rooted(text):
    """Tree rooted as in medicc.main for ancestor reconstruction (normal is a child of the root)."""
    tree = newick(text)
    tree.root_with_outgroup([c for c in tree.root.clades if c.name != 'diploid'][0].name)
    return tree


def leaf_sets(tree):
    return {frozenset(c.name for c in clade.get_terminals()) for clade in tree.get_nonterminals()}


@pytest.fixture(scope='module')
def meso5():
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    cn_str_dict = medicc.create_cn_str_dict(input_df)
    fst = medicc.io.read_fst()

    def evaluate(tree, n_cores=1):
        return medicc.reconstructed_tree_length(tree, cn_str_dict, fst, 'diploid', n_cores=n_cores)

    return input_df, evaluate


def test_two_moves_per_internal_edge_distinct_and_names_kept():
    tree = newick("(diploid,((a,b)i3,(c,d)i4)i1,(e,f)i2)i0;")
    before = io.StringIO()
    Phylo.write(tree, before, 'newick')
    neighbours = list(nni_neighbours(tree))
    # internal edges below a node with two non-normal children: i0-i1, i0-i2, i1-i3, i1-i4
    assert len(neighbours) == 8
    assert len({topology_key(t) for t in neighbours}) == 8
    assert topology_key(tree) not in {topology_key(t) for t in neighbours}
    for neighbour in neighbours:
        assert sorted(c.name for c in neighbour.find_clades()) == sorted(c.name for c in tree.find_clades())
        assert [c.name for c in neighbour.root.clades][0] == 'diploid'
    after = io.StringIO()
    Phylo.write(tree, after, 'newick')
    assert before.getvalue() == after.getvalue()  # the input tree is not changed


def test_small_trees_have_few_or_no_moves():
    assert list(nni_neighbours(newick("(diploid,(a,b)i1)i0;"))) == []
    assert len(list(nni_neighbours(newick("(diploid,(a,b)i1,c)i0;")))) == 2


def test_topology_key_ignores_internal_names_and_child_order():
    a = newick("(diploid,(x,(y,z)p)q)r;")
    b = newick("(((z,y)s,x)t,diploid)u;")
    c = newick("(diploid,((x,y)p,z)q)r;")
    assert topology_key(a) == topology_key(b) != topology_key(c)


def test_search_stops_at_a_local_optimum_and_respects_max_iter():
    tree = newick("(diploid,(a,b)i1,(c,d)i2)i0;")
    best, trace = nni_search(tree, lambda t: 7)
    assert topology_key(best) == topology_key(tree) and trace == [dict(step=0, tree_length=7, evaluated=0)]
    target = topology_key(list(nni_neighbours(tree))[-1])
    best, trace = nni_search(tree, lambda t: 1 if topology_key(t) == target else 5)
    assert topology_key(best) == target and [s['tree_length'] for s in trace] == [5, 1]
    calls = []

    def always_better(t):
        calls.append(t)
        return 10 - len(calls)

    _, trace = nni_search(tree, always_better, max_iter=2)
    assert trace[-1]['evaluated'] == 2 and len(calls) == 3  # the start tree and two candidates
    with pytest.raises(ValueError):
        nni_search(tree, lambda t: 1, max_iter=0)


def test_nni_improves_a_bad_meso5_tree(meso5):
    _, evaluate = meso5
    best, trace = nni_search(rooted(BAD_TREE), evaluate)
    assert trace[0] == dict(step=0, tree_length=98, evaluated=0)
    assert trace[-1]['tree_length'] == 67
    assert [s['tree_length'] for s in trace] == sorted((s['tree_length'] for s in trace), reverse=True)
    assert leaf_sets(best) == leaf_sets(rooted(open(DATA / 'meso5.new').read()))


def test_nni_score_is_the_tree_length_of_a_normal_run(meso5):
    input_df, evaluate = meso5
    for text in (BAD_TREE, open(DATA / 'meso5.new').read()):
        final_tree = medicc.main(input_df, medicc.io.read_fst(), input_tree=newick(text))[3]
        assert evaluate(rooted(text)) == evaluate(rooted(text), n_cores=2) == final_tree.total_branch_length()


def test_nni_in_main_is_independent_of_cores(meso5):
    input_df, _ = meso5
    results = []
    for n_cores in (1, 2):
        trace = []
        _, _, start, final_tree, output_df, events_df = medicc.main(
            input_df, medicc.io.read_fst(), input_tree=newick(BAD_TREE), n_cores=n_cores,
            reconstruct_events=True, nni=True, nni_trace=trace)
        assert trace[-1]['tree_length'] == final_tree.total_branch_length() == len(events_df) == 67
        assert topology_key(start) != topology_key(final_tree)
        results.append((topology_key(final_tree), trace, output_df))
    assert results[0][:2] == results[1][:2]
    pd.testing.assert_frame_equal(results[0][2], results[1][2])


def test_nni_with_a_custom_fst():
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    fst = medicc.io.read_fst(user_fst=ROOT / 'medicc' / 'objects' / 'wgd_asymm.fst')
    trace = []
    medicc.main(input_df, fst, input_tree=newick(BAD_TREE), nni=True, nni_max_iter=2, nni_trace=trace)
    assert trace[-1]['evaluated'] <= 2 and trace[-1]['tree_length'] <= trace[0]['tree_length']


def test_main_rejects_invalid_nni_options(meso5):
    input_df, _ = meso5
    with pytest.raises(medicc.core.MEDICCError, match='ancestral reconstruction'):
        medicc.main(input_df, medicc.io.read_fst(), ancestral_reconstruction=False, nni=True)
    with pytest.raises(medicc.core.MEDICCError, match='at least 1'):
        medicc.main(input_df, medicc.io.read_fst(), nni=True, nni_max_iter=0)


def test_cli_nni_writes_the_trace(tmp_path):
    tree_file = tmp_path / 'bad.new'
    tree_file.write_text(BAD_TREE)
    out = tmp_path / 'nni'
    run = subprocess.run([sys.executable, 'medicc2', DATA / 'meso5.tsv', out, '--tree', tree_file,
                          '--nni-mode', '--plot', 'none', '--no-plot-tree', '--prefix', 'case'],
                         capture_output=True, text=True, cwd=ROOT, timeout=600,
                         env={**os.environ, 'MPLBACKEND': 'Agg'})
    assert run.returncode == 0, run.stderr
    trace = pd.read_csv(out / 'case_nni_trace.tsv', sep='\t')
    assert list(trace.columns) == ['step', 'tree_length', 'evaluated']
    assert trace.iloc[0].tolist() == [0, 98, 0] and trace['tree_length'].iloc[-1] == 67
    summary = pd.read_csv(out / 'case_summary.tsv', sep='\t', header=None, index_col=0)[1]
    assert float(summary['tree_length']) == 67


@pytest.mark.parametrize('flags,message', [
    (['--nni-mode', '--topology-only'], '--topology-only'),
    (['--nni-max-iter', '3'], 'requires --nni-mode'),
    (['--nni-mode', '--nni-max-iter', '0'], 'at least 1'),
])
def test_cli_rejects_invalid_nni_options(tmp_path, flags, message):
    run = subprocess.run([sys.executable, 'medicc2', DATA / 'meso5.tsv', tmp_path / 'out', *flags],
                         capture_output=True, text=True, cwd=ROOT, timeout=600)
    assert run.returncode != 0 and message in run.stderr
