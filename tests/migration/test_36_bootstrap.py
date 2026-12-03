# Check the minimum and count the completed resamples with an explicit model.

from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import medicc
from medicc.core import MEDICCError

frame = medicc.io.read_and_parse_input_data(ROOT / "medicc/test_data/meso5.tsv")
tree = medicc.io.import_tree(ROOT / "medicc/test_data/meso5.new")
config = medicc.io.read_fst(no_wgd=True)

try:
    medicc.bootstrap.run_bootstrap(frame, N_bootstrap=4, fst=config, show_progress=False)
except MEDICCError as error:
    assert "at least 5" in str(error)
else:
    raise AssertionError("Expected bootstrap to reject fewer than five runs")

trees, support = medicc.bootstrap.run_bootstrap(
    frame, original_tree=tree, N_bootstrap=5, seed=1, fst=config, n_cores=2, show_progress=False)
assert trees["count"].sum() == 5
assert support is not None
print("PASS step 36")
