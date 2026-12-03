# Check the event count for each meso5 branch and for the whole fixed tree.
# The event implementation also verifies that each stage replays.

from pathlib import Path
import sys
from unittest.mock import patch

import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import medicc

frame = medicc.io.read_and_parse_input_data(ROOT / "medicc/test_data/meso5.tsv")
tree = medicc.io.import_tree(ROOT / "medicc/test_data/meso5.new")
model = medicc.io.read_fst()
with medicc.fstengine.Model(model) as handle:
    with patch.object(handle.lib, 'fstengine_history',
                      side_effect=AssertionError("Branch score was computed again")):
        _, _, _, tree, profiles, events = medicc.main(
            frame, model, input_tree=tree, reconstruct_events=True)
# Standalone callers can still get the same rows from profiles and branch lengths.
_, standalone = medicc.event_reconstruction.calculate_all_cn_events(tree, profiles, model_config=model)
pd.testing.assert_frame_equal(standalone, events)
assert len(events) == tree.total_branch_length() == 67
branches = events.index.get_level_values("sample_id")
for (_, child), count in tree.branch_wgd_counts.items():
    assert ((branches == child) & (events['type'] == 'wgd')).sum() == count
for node in tree.find_clades():
    if node.name not in (None, "diploid"):
        assert (branches == node.name).sum() == node.branch_length
print("PASS step 35")
