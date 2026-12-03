from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
from io import StringIO
from Bio import Phylo
from medicc.nni import nni_neighbours, topology_key, nni_search
tree = Phylo.read(StringIO("(diploid,(a,b)i1,(c,d)i2)i0;"), "newick")
original = topology_key(tree)
neighbours = list(nni_neighbours(tree))
assert len(neighbours) == 4 and len({topology_key(t) for t in neighbours}) == 4
assert topology_key(tree) == original
best, trace = nni_search(tree, lambda _: 7)
assert topology_key(best) == original and len(trace) == 1
print("PASS step 37")
