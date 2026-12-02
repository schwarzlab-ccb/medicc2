# REFERENCE for migration Step 32. Goes to tests/migration/test_32_branch_wgds.py.

from pathlib import Path
import io
import sys

from Bio import Phylo
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import medicc
from medicc.fstengine.model import Model, ModelConfig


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


def test_directed_branch_scores():
    with Model() as model:
        for parent, child, expected in [
            ('1', '2', (1, 0)),  # A single gain ties a doubling.
            ('1X1', '2X2', (1, 1)),
            ('2X2', '8X8', (2, 2)),
            ('3537', '8255', (8, 1)),  # One WGD ties two after the chromosome search.
            ('101', '000', (1, 0)),  # One loss spans the zero and beats the initial bound by one.
            ('0', '1', (float('inf'), None)),
        ]:
            model.clear()
            assert model.branch_score(parent, child) == expected
            model.clear()
            assert model.score(parent, child, directed=True) == expected[0]
    with Model(ModelConfig(no_wgd=True)) as model:
        assert model.branch_score('1X1', '2X2') == (2, 0)


if __name__ == '__main__':
    test_directed_branch_scores()
    test_default_wgds_on_internal_and_terminal_edges()
    print('PASS step 32')
