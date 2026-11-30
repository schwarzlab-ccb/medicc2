from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
from medicc.fstengine.model import Model
with Model() as model:
    first = model.score("1221X3", "2112X1")
    model._finish_row()
    assert model.score("1221X3", "2112X1") == first
print("PASS step 31")
