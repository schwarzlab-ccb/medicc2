# Fall back to neighbour joining: when FastME is missing (with a warning), when asked for,
# and with fewer than 4 samples.
from pathlib import Path
import logging
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import medicc
from medicc.bootstrap import compare_trees


class Collect(logging.Handler):
    def __init__(self):
        super().__init__(logging.WARNING)
        self.messages = []

    def emit(self, record):
        self.messages.append(record.getMessage())


log = Collect()
logging.getLogger("medicc").addHandler(log)
input_df = medicc.io.read_and_parse_input_data(ROOT / "medicc/test_data/meso5.tsv")
fst = medicc.io.read_fst()

assert medicc.core.select_tree_method("nj", "no-such-program", 6) == ("nj", "no-such-program")
assert medicc.core.select_tree_method("fastme", "no-such-program", 6) == ("nj", None)
assert medicc.core.select_tree_method("fastme", "fastme", 3) == ("nj", None)
try:
    medicc.core.select_tree_method("upgma", "fastme", 6)
    raise AssertionError("unknown tree method was accepted")
except medicc.core.MEDICCError:
    pass

log.messages.clear()
nj_tree = medicc.main(input_df, fst, tree_method="nj")[3]
assert not log.messages
tree = medicc.main(input_df, fst, fastme="no-such-program")[3]
assert any("FastME was not found" in m and "neighbour joining" in m for m in log.messages)
assert compare_trees(tree, nj_tree) and tree.total_branch_length() == nj_tree.total_branch_length()

log.messages.clear()
medicc.main(input_df.loc[["diploid", "leaf_3", "leaf_4"]], fst)
assert any("FastME needs at least 4 samples (3 given)" in m for m in log.messages)
print("PASS step 40")
