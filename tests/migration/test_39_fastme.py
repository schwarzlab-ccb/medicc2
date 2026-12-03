# FastME tree inference: the normal is the outgroup, an additive tree is recovered, and sample
# names longer than FastME's 64-byte limit come back unchanged.
from pathlib import Path
import io
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import numpy as np
from Bio import Phylo
import medicc
from medicc.bootstrap import compare_trees

assert medicc.core.find_fastme("fastme"), "put fastme on PATH (mamba activate medicc-migration)"
# additive distances of the unrooted tree ((a,b),(c,(d,e)),diploid)
LABELS = ["diploid", "a", "b", "c", "d", "e"]
TRUE = Phylo.read(io.StringIO("(diploid:11,((a:3,b:4)x:100000000,(c:7,(d:1,e:2)y:6)z:5)w:0);"), "newick")
distances = np.array([[TRUE.distance(x, y) for y in LABELS] for x in LABELS])

tree = medicc.core.infer_tree_topology(distances, LABELS, "diploid", method="fastme")
assert "diploid" in [c.name for c in tree.root.clades]
assert {frozenset(c.name for c in clade.get_terminals()) for clade in tree.get_nonterminals()} >= \
    {frozenset("ab"), frozenset("de"), frozenset("cde")}

long_labels = ["diploid"] + [name + "_" + "x" * 98 for name in LABELS[1:]]  # 100 characters
long = medicc.core.infer_tree_topology(distances, long_labels, "diploid", method="fastme")
assert sorted(c.name for c in long.get_terminals()) == sorted(long_labels)
for clade in long.get_terminals():
    clade.name = clade.name.split("_")[0]
assert compare_trees(tree, long)
print("PASS step 39")
