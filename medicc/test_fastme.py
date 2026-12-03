"""Tests of tree inference with FastME and neighbour joining (medicc.core.infer_tree_topology)."""
import io
import logging
import os
import pathlib
import subprocess
import sys

import numpy as np
import pytest
from Bio import Phylo

import medicc
from medicc.bootstrap import compare_trees
from medicc.conftest import find_test_fastme
from medicc.core import MEDICCError, infer_tree_topology, select_tree_method

ROOT = pathlib.Path(__file__).parent.parent.absolute()
DATA = pathlib.Path(__file__).parent / 'test_data'
MISSING = '/nonexistent/fastme'

# additive distances of the unrooted tree (diploid, ((a, b), (c, (d, e))))
LABELS = ['diploid', 'a', 'b', 'c', 'd', 'e']
TRUE_TREE = "(diploid:11,((a:3,b:4)x:30,(c:7,(d:1,e:2)y:6)z:5)w:0);"


def additive_distances():
    tree = Phylo.read(io.StringIO(TRUE_TREE), 'newick')
    return np.array([[tree.distance(x, y) for y in LABELS] for x in LABELS])


def leaf_sets(tree):
    return {frozenset(c.name for c in clade.get_terminals()) for clade in tree.get_nonterminals()}


def run_medicc2(*args):
    return subprocess.run([sys.executable, 'medicc2', *map(str, args)], capture_output=True, text=True,
                          cwd=ROOT, timeout=600, env={**os.environ, 'MPLBACKEND': 'Agg'})


@pytest.fixture
def warnings_of_medicc(caplog):
    caplog.set_level(logging.WARNING, logger='medicc')
    return caplog


@pytest.mark.fastme
@pytest.mark.parametrize('method', ['fastme', 'nj'])
def test_both_methods_recover_an_additive_tree_rooted_on_the_normal(method):
    tree = infer_tree_topology(additive_distances(), LABELS, 'diploid', method=method,
                               fastme=find_test_fastme())
    assert 'diploid' in [c.name for c in tree.root.clades]
    assert leaf_sets(tree) >= {frozenset('ab'), frozenset('de'), frozenset('cde')}
    assert all(len(c.clades) == 2 for c in tree.get_nonterminals() if c is not tree.root)


@pytest.mark.fastme
def test_long_sample_names_round_trip():
    long_labels = ['diploid'] + [name + '_' + 'x' * 98 for name in LABELS[1:]]  # 100 characters
    short = infer_tree_topology(additive_distances(), LABELS, 'diploid', fastme=find_test_fastme())
    long = infer_tree_topology(additive_distances(), long_labels, 'diploid', fastme=find_test_fastme())
    assert sorted(c.name for c in long.get_terminals()) == sorted(long_labels)
    for clade in long.get_terminals():
        clade.name = clade.name.split('_')[0]
    assert compare_trees(short, long)


@pytest.mark.fastme
@pytest.mark.parametrize('name', ['a b', 'a\tb', 'a(b', 'a)b', 'a,b', 'a:b', 'a;b', "a'b"])
def test_names_with_whitespace_or_newick_punctuation(name):
    labels = [name if label == 'a' else label for label in LABELS]
    tree = infer_tree_topology(additive_distances(), labels, 'diploid', fastme=find_test_fastme())
    assert sorted(c.name for c in tree.get_terminals()) == sorted(labels)


@pytest.mark.fastme
def test_fastme_tree_of_main_has_the_normal_as_outgroup():
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    labels, _, _, tree, _, _ = medicc.main(input_df, medicc.io.read_fst(), fastme=find_test_fastme())
    assert sorted(c.name for c in tree.get_terminals()) == sorted(labels)
    assert 'diploid' in [c.name for c in tree.root.clades]


def test_select_tree_method():
    assert select_tree_method('nj', MISSING, 6) == ('nj', MISSING)
    assert select_tree_method('fastme', MISSING, 6) == ('nj', None)
    assert select_tree_method('fastme', 'fastme', 3) == ('nj', None)
    with pytest.raises(MEDICCError, match='Unknown tree method'):
        select_tree_method('upgma', 'fastme', 6)


def test_unusable_fastme_falls_back_to_neighbour_joining(tmp_path, warnings_of_medicc):
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    fst = medicc.io.read_fst()
    nj_tree = medicc.main(input_df, fst, tree_method='nj')[3]
    not_executable = tmp_path / 'not_executable'
    not_executable.write_text('#!/bin/sh\n')
    failing = tmp_path / 'failing'
    failing.write_text('#!/bin/sh\nexit 1\n')
    failing.chmod(0o755)
    for fastme, message in ((MISSING, 'FastME was not found'),
                            (not_executable, 'FastME was not found'),
                            (failing, 'FastME could not be used')):
        warnings_of_medicc.clear()
        tree = medicc.main(input_df, fst, fastme=fastme)[3]
        assert message in warnings_of_medicc.text
        assert 'using neighbour joining instead' in warnings_of_medicc.text
        assert compare_trees(tree, nj_tree)
        assert tree.total_branch_length() == nj_tree.total_branch_length()


def test_fewer_than_four_samples_use_neighbour_joining(warnings_of_medicc):
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    medicc.main(input_df.loc[['diploid', 'leaf_3', 'leaf_4']], medicc.io.read_fst())
    assert 'FastME needs at least 4 samples (3 given)' in warnings_of_medicc.text


def test_two_samples_need_no_tree_method():
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    tree = medicc.main(input_df.loc[['diploid', 'leaf_3']], medicc.io.read_fst(), fastme=MISSING)[3]
    assert sorted(c.name for c in tree.get_terminals()) == ['diploid', 'leaf_3']


def test_bootstrap_warns_once_without_fastme(warnings_of_medicc):
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    medicc.bootstrap.run_bootstrap(input_df, N_bootstrap=5, show_progress=False, fastme=MISSING)
    assert warnings_of_medicc.text.count('FastME was not found') == 1


def test_cli_without_fastme_equals_neighbour_joining(tmp_path):
    flags = ('--plot', 'none', '--no-plot-tree', '--prefix', 'case')
    run = run_medicc2(DATA / 'meso5.tsv', tmp_path / 'missing', '--fastme', MISSING, *flags)
    assert run.returncode == 0, run.stderr
    assert 'using neighbour joining instead' in run.stdout + run.stderr
    run = run_medicc2(DATA / 'meso5.tsv', tmp_path / 'nj', '--tree-method', 'nj', *flags)
    assert run.returncode == 0, run.stderr
    for name in ('case_final_tree.new', 'case_branch_lengths.tsv', 'case_summary.tsv'):
        assert (tmp_path / 'missing' / name).read_text() == (tmp_path / 'nj' / name).read_text()


def test_cli_rejects_unknown_tree_method(tmp_path):
    run = run_medicc2(DATA / 'meso5.tsv', tmp_path / 'out', '--tree-method', 'upgma')
    assert run.returncode != 0 and '--tree-method' in run.stderr


def test_tree_input_does_not_need_fastme(tmp_path, warnings_of_medicc):
    input_df = medicc.io.read_and_parse_input_data(DATA / 'meso5.tsv')
    tree = medicc.io.import_tree(DATA / 'meso5.new')
    medicc.main(input_df, medicc.io.read_fst(), input_tree=tree, fastme=MISSING)
    assert 'FastME' not in warnings_of_medicc.text
