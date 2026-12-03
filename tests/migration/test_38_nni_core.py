# Wire NNI into main() and medicc2: a bad meso5 start tree gets shorter (98 -> 67),
# with the same result on 1 and 2 cores, and the CLI writes the NNI trace.
from pathlib import Path
import io
import os
import subprocess
import sys
import tempfile
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import pandas as pd
from Bio import Phylo
import medicc
from medicc.nni import topology_key

DATA = ROOT / "medicc/test_data"
# meso5 with shuffled leaves: tree length 98; NNI recovers the tree of meso5.new (67)
BAD_TREE = "(diploid,((leaf_1,(leaf_3,leaf_0)internal_4)internal_2,(leaf_4,leaf_2)internal_3)internal_1);"


def tree_length(tree):
    return sum(child.branch_length for clade in tree.find_clades() for child in clade.clades)


input_df = medicc.io.read_and_parse_input_data(DATA / "meso5.tsv")
results = {}
for n_cores in (1, 2):
    trace = []
    _, _, start_tree, final_tree, output_df, events_df = medicc.main(
        input_df, medicc.io.read_fst(), input_tree=Phylo.read(io.StringIO(BAD_TREE), "newick"),
        n_cores=n_cores, reconstruct_events=True, nni=True, nni_trace=trace)
    assert trace[0] == dict(step=0, tree_length=98, evaluated=0)
    assert trace[-1]["tree_length"] == tree_length(final_tree) == len(events_df) == 67
    assert topology_key(start_tree) != topology_key(final_tree)
    results[n_cores] = (topology_key(final_tree), trace)
assert results[1] == results[2]

try:
    medicc.main(input_df, medicc.io.read_fst(), ancestral_reconstruction=False, nni=True)
    raise AssertionError("NNI without ancestors was accepted")
except medicc.core.MEDICCError:
    pass

with tempfile.TemporaryDirectory() as tmp:
    tree_file = Path(tmp) / "bad.new"
    tree_file.write_text(BAD_TREE)
    out = Path(tmp) / "nni"
    run = subprocess.run([sys.executable, "medicc2", DATA / "meso5.tsv", out, "--tree", tree_file,
                          "--nni-mode", "--plot", "none", "--no-plot-tree", "--prefix", "case"],
                         capture_output=True, text=True, cwd=ROOT, env={**os.environ, "MPLBACKEND": "Agg"})
    assert run.returncode == 0, run.stderr
    trace = pd.read_csv(out / "case_nni_trace.tsv", sep="\t")
    assert list(trace.columns) == ["step", "tree_length", "evaluated"]
    assert trace.iloc[0].tolist() == [0, 98, 0] and trace["tree_length"].iloc[-1] == 67
print("PASS step 38")
