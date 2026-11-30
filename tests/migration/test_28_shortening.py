from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
from medicc.fstengine.shortening import prepare, pair
from medicc.fstengine.model import Model
x, y = "111X22", "122X44"
assert pair(prepare(x), prepare(y)) == ("11X2", "12X4")
assert pair(prepare("1XX1"), prepare("2XX2")) == ("1XX1", "2XX2")
with Model() as model:
    assert model.score(x, y) == model.score(*pair(prepare(x), prepare(y)))
print("PASS step 28")