"""Tests of the fstengine model (medicc.fstengine), the default model of MEDICC2."""
import io
import os
import pathlib
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from Bio import Phylo

import medicc
from medicc.fstengine import Model
from medicc.fstengine.model import PARTS_FILE

ROOT = pathlib.Path(__file__).parent.parent.absolute()
INF = 100000000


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


def test_branch_scores_match_fixed_count_oracle(a_only_oracle):
    words, no_wgd, _ = a_only_oracle
    doubled = [words.index(''.join(str(min(8, 2 * int(c))) for c in word)) for word in words]
    # Extend each exact-k history by one WGD and one more loss/gain pass.
    costs = [no_wgd]
    for _ in range(2):
        costs.append(1 + np.min(costs[-1][:, :, None] + no_wgd[doubled][None, :, :], axis=1))
    best = np.min(costs, axis=0)
    fewest = np.argmin(costs, axis=0)
    with Model() as model:
        for i, parent in enumerate(words):
            for j, child in enumerate(words):
                count = fewest[i, j] if np.isfinite(best[i, j]) else None
                assert model.branch_score(parent, child) == (best[i, j], count), (parent, child)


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
