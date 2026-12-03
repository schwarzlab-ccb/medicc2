from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
from medicc.fstengine.model import Model, ModelConfig

with Model() as model:
    cost, stages = model.history("1X1", "2X2")
    assert model.history("1X1", "2X2", branch_score=model.branch_score("1X1", "2X2")) == (cost, stages)
    current = "1X1"
    for stage in stages:
        assert stage["before"] == current
        current = stage["after"]
    assert current == "2X2" and cost == 1
    assert sum(stage["type"] == "wgd" for stage in stages) == 1

with Model(ModelConfig(no_wgd=True)) as model:
    cost, stages = model.history("1X1", "2X2")
    assert model.history("1X1", "2X2", branch_score=(2, 0)) == (cost, stages)
    assert cost == 2
    assert all(stage["type"] != "wgd" for stage in stages)
print("PASS step 34")
