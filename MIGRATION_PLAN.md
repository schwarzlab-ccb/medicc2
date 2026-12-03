# Build plan: a capped full-FST engine for MEDICC2, from master, like a developer

**Updated 2026-12-01.** You build the engine yourself, one file at a time, in the order a developer
with an idea (and no finished code) would build it. Older plans (only on the other machine): `../backups/MIGRATION_PLAN.codex-20261111.md`,
`../backups/MIGRATION_PLAN.claude-v1-20261111.md`.

## <a id="contents"></a>Contents

* [Where this order comes from](#story)
* [How we work](#how)
* [The model in plain words](#plain)
* [Phase 0 — Clean ground](#phase-0) (Steps 0.1–0.4)
* [Phase 1 — An answer key you trust](#phase-1) (Steps 1–3)
* [Phase 2 — Make the model's parts yourself](#phase-2) (Step 4)
* [Phase 3 — The simplest engine that is correct](#phase-3) (Steps 5–11)
* [Phase 4 — Plug it into MEDICC as the default](#phase-4) (Steps 12–21)
* [Phase 5 — Make it fast, without changing one answer](#phase-5) (Steps 22–31)
* [Phase 6 — Tell the story: event histories](#phase-6) (Steps 32–36)
* [Phase 7 — Better trees: NNI and FastME](#phase-7) (Steps 37–41)
* [Phase 8 — Ship it](#phase-8) (Steps 42–48, ending with [default per-branch WGD counts](#step-48))
* [References: how close each one is to REF](#references)
* [Appendix: what we keep and what we never build](#appendix)

---

| | Path (relative to `~/Projects/project-medicc`) | Revision | Mamba env |
|---|---|---|---|
| **REF (answer key)** | `medicc-full-fst-lloh-wgd2-capped-x2` | branch `full-fst-lloh-wgd2-capped-x2`, commit `a0ff789` (Codex speed pass on top of tag `openfst-implementation`, `3ece895`); checkout is at `578c60a`, which only adds PGO build files on top | `medicc-codex-ref` |
| **NEW (you build here)** | `feature-full-fst-capped-wgd2` | branch `feature-full-fst-capped-wgd2` (master baseline `04e9bfe`) | `medicc-migration` |

```bash
mamba activate medicc-migration
cd ~/Projects/project-medicc/feature-full-fst-capped-wgd2
```

---

## <a id="story"></a>Where this order comes from

The order follows how the code was **really** built. The records are on `ramses-login` in
`/scratch/cnie/openfst_native_20261111/`:

1. **The engine grew in small steps** (`revisions/development_scripts/`, `DESIGN.rst`, `REPORT.rst`):
   first a 168-line engine (`src/native_unsegmented.cpp`) with plain Dijkstra, no tricks.
   It was checked against an independent oracle. Then, one at a time:
   chromosome splitting → exact score cache → A* → bounds → pair filter.
   After each one: the same answers, and a timing.
   A last speed pass (`performance_20261111/`, REF commit `a0ff789`) removed A* from joins,
   added "prove a known answer", a simpler composition filter, and a bounded cache kept across rows.
2. **Then it went into master** (`master_migration/BRIEF.md`, `steps/`, `patches/`):
   tech stack → native model as **opt-in** (master's default unchanged) → native as **default** → NNI → FastME → FastME fallback.
   We skip the opt-in switch: the engine goes straight in as the default.

Two lessons from those records:
* A speed trick is not always faster. A* alone was **slower** than Dijkstra on most cases (`REPORT.rst`).
  The bounds and the pair filter made it pay off, but only for pair distances. So you measure after every speed step.
* Output differences are of two kinds. A **format** difference (`0.0` vs `0`) is fine.
  A **meaning** difference (a distance, a branch length, a tree) must be explained, never patched over.

---

## <a id="how"></a>How we work

**You are the developer. REF is the answer key, not the source.**

1. The assistant says: **"Please type `<file>` now."** One file per step.
   If a step also needs a one-line hook in another file, the step says so.
2. Each step has: **Problem** (what is wrong or missing now) → **Idea** (how to fix it) → **Type** → **Test** → **Peek**.
3. Try first. Write the test, see it fail, then write the code. Peek at REF only when you are stuck, or after you finish, to compare.
4. Tell the assistant when you are done. The assistant reviews your file. When the test passes, you commit.

**Rules:**

* **Nothing is copied.** You make generated data with your own tools. The only exception is raw input data
  (patient copy numbers such as `meso5.tsv`): you did not create the patients, so you may take that file.
* Use REF's names (`join`, `resolve`, `score`, `ModelConfig`, ...). Then later steps and REF's tests line up.
  **One exception:** REF calls the engine `native`; you call it `fstengine` (see [Names](#names)).
* Your file does not need to match REF line by line. It must give the same **answers**.
* For a file that exists in master, change only what the step needs.
* **Speed steps never change answers.** Each one re-runs the golden test (Step 11) and the timing (Step 22).
* **References.** From Step 7 on, each step names a checked reference file in REF's folder
  `../medicc-full-fst-lloh-wgd2-capped-x2/reference/` (`stepNN_K_<file>`, where `K` is the file's place in
  the step's **Order**, so `ls` lists them in typing order). Each one is the **smallest**
  version that is correct for that step: it builds, passes the step's tests and gives the same answers
  as the steps before. Its header says what is left out until later. It is a peek, like REF. See the
  [table of how close each one is to REF](#references). From Step 23 on, a reference that changes an
  existing file marks the changes against the previous version: `>>> Step NN` starts new or changed
  code, `<<< Step NN` ends it, `--- Step NN` marks code to remove.

### <a id="names"></a>Names: `fstengine`, not `native`

REF calls the C++ engine `native` (`medicc.native`, `native.cpp`, `nf_*` functions). The word only made sense next to the
earlier *customized* engine it replaced ("native OpenFST" vs "our own graph code"). That engine is not in this repository, so the
name would mean nothing to a reader. You call it **`fstengine`**: MEDICC's FST engine, which answers every cost question
(pair distances, joins, ancestors, event histories) by composing the model FSTs on the fly and searching them. It sits next to
`medicc.core`, which runs the pipeline, and is clearly different from master's legacy fstlib code. The compiled library is `_fstengine.so`
(REF: `_engine.so`). In plain sentences the plan still says "the engine".

| REF | NEW |
|---|---|
| `medicc/native/` (package `medicc.native`) | `medicc/fstengine/` (package `medicc.fstengine`) |
| `medicc/native/src/native.cpp` | `medicc/fstengine/src/fstengine.cpp` |
| `medicc/native/_engine*.so` | `medicc/fstengine/_fstengine*.so` |
| C functions `nf_load`, `nf_score`, `nf_join`, ... | `fstengine_load`, `fstengine_score`, `fstengine_join`, ... |
| C functions `am_string`, `am_drop`, ... ("ancestor message") | unchanged |
| `medicc/test_native.py` | `medicc/test_fstengine.py` |
| `_native_stage_events`, `_check_native_options` | `_fstengine_stage_events`, `_check_fstengine_options` |

All other names follow REF. When you **peek**, translate: REF's `medicc/native/src/search.hpp` is your `medicc/fstengine/src/search.hpp`.

**Lesson tests** live in `tests/migration/`. **They are not in REF**: REF's own tests are `medicc/test_*.py`. The plan gives each lesson test, so you never look for it in REF. They are plain scripts, not pytest. Each Python one starts with:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
```

Run from NEW's root: `python -B tests/migration/test_NN_name.py`.

**CLion.** After you add a header in `medicc/fstengine/src/` or a C++ test in `tests/migration/`, run
`python tools/clion_compile_commands.py` (a local helper, not in git). It rewrites `compile_commands.json`, so CLion finds OpenFST
and reads each header in the right context. CLion picks the change up by itself (or: right-click the file → Reload Compilation Database).

**C++ lesson tests.** Headers are parts of **one** file (`fstengine.cpp`), in this order:
`types.hpp`, `fst_operations.hpp`, `search.hpp`, `messages.hpp`, `scoring.hpp`
(later also `astar.hpp`, `pair_filter.hpp`, `bounds.hpp`, `history.hpp`). A test includes `<cassert>` and then the list up to its step.

```bash
mkdir -p build/migration
"${CXX:-c++}" -std=c++17 -I. -I"$CONDA_PREFIX/include" tests/migration/test_NN_name.cpp \
  -L"$CONDA_PREFIX/lib" -Wl,-rpath,"$CONDA_PREFIX/lib" -lfst -o build/migration/test_NN_name
build/migration/test_NN_name
```

---

## <a id="plain"></a>The model in plain words

* **Profile.** One sample's copy numbers as a string. Each character is one bin, `0`..`8`. `X` separates chromosomes. Example: `"12X3"`.
* **Edge.** One branch of the tree: **parent → child**.
* **A.** Small changes on one edge: losses (`L_LOH`; a loss can go to 0, which is LOH), then gains (`G`). `A = L_LOH ∘ G` (`∘` = "first this, then that").
* **D.** One whole-genome doubling (WGD): every CN doubles, capped at 8: `D(c) = min(2c, 8)`. A WGD costs **1 for the whole genome**.
* **P.** All that can happen on one edge: `P = A + ADA + ADADA` (`+` = "or"). So 0, 1 or 2 WGDs.
* **T(parent, child).** The cheapest cost along one edge. Directed: `T(0→1)` is impossible.
* **K(x, y).** Distance between two samples: `min over z of T(z, x) + T(z, y)`. Example: `K(0, 1) = 1`.
* **Weighted graph (FST).** A compact store for many strings and their costs. OpenFST does the heavy work.
* **Message.** A graph of **all** best ancestor strings for a subtree, plus an `offset` (a cost kept outside the graph).
* **Join** (bottom-up): two children's messages → the parent's message. Keep **every** tied best ancestor.
* **Resolve** (top-down): the parent is fixed → pick one best child string.
* **Bounds.** Lower bound: "it cannot cost less". Upper bound: "we found a way at this cost". They speed up the search. They never change the answer.

**The big idea of the engine:** never build `P` in full (it is huge). For each WGD count `k` (0, 1, 2) build the graph
`(AD)^k ∘ A ∘ child` **lazily** (OpenFST `ComposeFst` makes states only when the search asks), search it, and add `k` once.

---

# <a id="phase-0"></a>Phase 0 — Clean ground

[↑ Contents](#contents)

**Theme:** master runs cleanly on the modern stack, before we add anything.
(The agent's step 1: "never downgrade the new stack; move master forward".)

## Step 0.1: done already

**Files** (paths from NEW's root)

* **Test:** done (nothing to type)

Python 3.12 / NumPy 2 / pandas 3 fixes in `plot.py` (`np.vstack`), `io.py`, `event_reconstruction.py`, packaging pins.
Tests are back in `medicc/`. `pyproject.toml` has `testpaths = ["medicc"]` and skips `tests/migration/`.

```bash
python -m pytest medicc/test_fsts.py medicc/test_medicc.py -q -k 'fstlib or help_box' --timeout=60   # 67 passed
```

## Step 0.2: `medicc/sim.py` — `rcoal` crashes on pandas 3

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/sim.py`
* **Edit in NEW:** `medicc/sim.py`
* **Test:** create `tests/migration/test_00_sim.py` (done)

**Problem.** `python -c "import medicc.sim as s; s.rcoal(4)"` fails with `KeyError: 0`.
`edge.iloc[root][0]` now means "the column named 0", not "the first column".
**Idea.** Use the column names: `['a']`, `['b']`, and `edge.loc[root, 'b']`. Start `reordered` from the first row, not an empty frame.
**Type:** the fix in `rcoal`.
**Test:** `tests/migration/test_00_sim.py`:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import medicc.sim
tree = medicc.sim.rcoal(4)
assert sorted(c.name for c in tree.get_terminals()) == ["diploid", "sp_0001", "sp_0002", "sp_0003", "sp_0004"]
print("PASS step 0.2")
```

**Peek:** `diff -u medicc/sim.py ../medicc-full-fst-lloh-wgd2-capped-x2/medicc/sim.py`.

## Step 0.3: `medicc/plot.py` — old matplotlib calls

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/plot.py`
* **Edit in NEW:** `medicc/plot.py`
* **Test:** create `tests/migration/test_00_plot.py` (done)

**Problem.** The test below fails with `PendingDeprecationWarning: The set_constrained_layout_pads ...`.
Also `groupby('chrom')` on a category column needs `observed=False` in pandas 3.
**Idea.** Use `layout='constrained'` and `fig.get_layout_engine().set(...)`. Add `observed=False` to each `groupby('chrom' ...)`.
**Type:** the fixes in `plot.py`.
**Test:** `tests/migration/test_00_plot.py`:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import warnings
import matplotlib
matplotlib.use("Agg")
import medicc
frame = medicc.io.read_and_parse_input_data(ROOT / "examples/simple_example/simple_example.tsv")
with warnings.catch_warnings():
    warnings.simplefilter("error")
    medicc.plot.plot_cn_profiles(frame)
print("PASS step 0.3")
```

## Step 0.4: `medicc/tools.py` — `iteritems` is gone

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/tools.py`
* **Edit in NEW:** `medicc/tools.py`
* **Test:** a `grep` and an import, see below (done)

**Problem.** `df.iteritems()` does not exist in pandas 2+.
**Idea.** `df.items()`, and `observed=False` in the `groupby`.
**Test:** `grep -n iteritems medicc/tools.py` finds nothing, and `python -c "import medicc.tools"` works.

---

# <a id="phase-1"></a>Phase 1 — An answer key you trust

[↑ Contents](#contents)

**Theme:** before you write a fast engine, have a slow, simple one that you are sure of.
Every later step is checked against it.

## Step 1: `medicc/factory.py` — capped WGD (done)

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/factory.py`
* **Edit in NEW:** `medicc/factory.py`
* **Test:** `tests/migration/test_01_wgd_cap.py` (done)

`create_1step_WGD_fst(..., wgd_x2=True, wgd_cap=True)` caps doubling at 8. Commit `8ec7bc6`.
**Test:** `python -B tests/migration/test_01_wgd_cap.py`.

## Step 2: `tests/oracle.py` — the slow oracle (done)

**Files** (paths from NEW's root)

* **Read in REF:** REF has no oracle script (its tests only load the frozen golden file)
* **Create in NEW:** `tests/oracle.py`
* **Test:** `tests/migration/test_02_oracle.py` (done)

Builds literal fstlib graphs and pushes small inputs through them. `directed(x, y)` = `T`, `kernel(x, y)` = `K`,
`optimum(left, right)` = all best ancestors.
**Test:** `python -B tests/migration/test_02_oracle.py`.

## Step 3: `tests/make_golden.py` — freeze the oracle's answers

**Files** (paths from NEW's root)

* **Read in REF:** REF has no generator; compare your output with `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_data/two_bin_oracle.npz`
* **Create in NEW:**
  * `tests/make_golden.py`
  * `medicc/test_data/two_bin_oracle.npz` (the second one is written by the first)
* **Test:** create `tests/migration/test_03_golden.py`

**Problem.** The oracle is slow. You will check the engine many times. You do not want to wait each time.
**Idea.** Run the oracle once on **every** two-bin profile (`"00"` .. `"88"`, 81 words) and save the answers:
`words` (81), `directed` (81×81, `T`) and `undirected` (81×81, `K`). Use `inf` for "impossible".
Save to `medicc/test_data/two_bin_oracle.npz`. (REF has a file with this name and these keys. Yours is made by your own oracle.)
**Type:** `tests/make_golden.py`. Run it once. It can take some minutes.
**Test:** `tests/migration/test_03_golden.py` — it checks the file **makes sense**, not that it matches REF:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import numpy as np
with np.load(ROOT / "medicc/test_data/two_bin_oracle.npz") as f:
    words = f["words"].tolist()
    directed, kernel = f["directed"], f["undirected"]
assert set(words) == {f"{a}{b}" for a in range(9) for b in range(9)}
assert directed.shape == kernel.shape == (81, 81)
assert np.array_equal(kernel, kernel.T)                       # K is symmetric
assert np.all(np.diag(directed) == 0)                         # no change costs 0
assert np.isinf(directed[words.index("00"), words.index("11")])  # cannot gain from 0
assert np.all(kernel <= directed)                            # the child itself can be the ancestor
print("PASS step 3")
```

**Extra check (one time):** compare your file with REF's. They should be equal. If not, one of the two oracles is wrong. Find out which.

```bash
python -c "import numpy as np; a=np.load('medicc/test_data/two_bin_oracle.npz'); b=np.load('../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_data/two_bin_oracle.npz'); print(all(np.array_equal(a[k], b[k]) for k in ('directed','undirected')))"
```


---

# <a id="phase-2"></a>Phase 2 — Make the model's parts yourself

[↑ Contents](#contents)

**Theme:** the C++ engine needs the small transducers `L_LOH`, `G`, `A` and `AD`. You already know how to build them in Python. Build them, and write them to a file that C++ can read.

## Step 4: `tools/export_model_parts.py` — write `medicc/objects/ancestral_parts.txt`

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/tools/export_model_parts.py` (reference written for you; untracked, only in your local REF folder)
  * `../medicc-full-fst-lloh-wgd2-capped-x2/tools/check_model_parts.py` (checker; same)
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/objects/ancestral_parts.txt` (REF's frozen file)
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/native.cpp`, function `load_model` (how the file is read)
* **Create in NEW:**
  * `tools/export_model_parts.py`
  * `medicc/objects/ancestral_parts.txt` (the second one is written by the first)
* **Test:** create `tests/migration/test_04_model_parts.py`

**Problem.** C++ cannot call fstlib. The engine needs the primitives as plain data.
**Idea.** Build the parts with `medicc.factory` (as `tests/oracle.py::get_parts` does):

* `L_LOH` and `G` from the factory.
* `A = L_LOH ∘ G`, then make it small (determinize/minimize where fstlib allows).
* `D` = capped doubling **with cost 0** (the WGD cost is added once per genome by the engine, not per bin). See `doubling()` in your oracle.
* `AD = A ∘ D`, made small.

Write each one as a text record:

```
NAME n_states start n_arcs
final cost of state 0 ... state n-1          (one line)
source ilabel olabel cost target             (one line per arc)
```

Labels in the file: CN `0..8` → `0..8`, `X` → `9`. (C++ adds 1 later, so OpenFST label 0 can stay "epsilon".)
Choose and document a number for "not final".
**Type:** `tools/export_model_parts.py`. Run it.
**Test:** `tests/migration/test_04_model_parts.py` — reads your file back:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
tokens = iter((ROOT / "medicc/objects/ancestral_parts.txt").read_text().split())
seen = set()
for name in tokens:
    seen.add(name)
    states, start, count = (int(next(tokens)) for _ in range(3))
    assert states > 0 and 0 <= start < states
    finals = [float(next(tokens)) for _ in range(states)]
    for _ in range(count):
        s, i, o, w, t = (int(next(tokens)) for _ in range(5))
        assert 0 <= s < states and 0 <= t < states and 0 <= i <= 9 and 0 <= o <= 9 and w >= 0
assert {"L_LOH", "G", "A", "AD"} <= seen
print("PASS step 4")
```

Your state and arc counts may differ from REF's file (REF: `A` 212 states / 15688 arcs, `AD` 74 / 3108). That is fine.
The real proof is Step 11: the engine with **your** file must match the golden answers.
**Peek:** how REF's loader reads the file: `load_model` in `REF/medicc/native/src/native.cpp`.
**Note:** this script is **new**: REF has no exporter. REF ships `ancestral_parts.txt` as a frozen file (added in `3ece895`);
older branches copied it from `assets/`. The only partial generator is `scripts/generate_capped_ad.py` at tag
`customized-fst-implementation` (`git show customized-fst-implementation:scripts/generate_capped_ad.py`), which reads `A`
from an existing file and writes only the `AD` block. REF's file also has `LOH`, `LG` and `W1` blocks that the engine never loads.

---

# <a id="phase-3"></a>Phase 3 — The simplest engine that is correct

[↑ Contents](#contents)

**Theme:** a small C++ engine with plain Dijkstra search. No splitting, no cache, no A*, no bounds.
It is slow but correct. (This is the real first version: `src/native_unsegmented.cpp`, 168 lines.)
All files are in `medicc/fstengine/src/`. Read [the model in plain words](#plain) first.

## Step 5: `types.hpp` — the shared words

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/types.hpp`
* **Create in NEW:** `medicc/fstengine/src/types.hpp` (first run `mkdir -p medicc/fstengine/src`)
* **Test:** create `tests/migration/test_05_types.cpp` (a lesson test: not in REF, the code is below)

**Problem.** Every C++ file needs the same names for a cost, a graph, a message and the model.
**Idea.** `W` = `fst::TropicalWeightTpl<double>` (costs add along a path; take the minimum between paths).
`Arc`, `Fst`, `Vec`, `Ptr` = OpenFST graph types. `Message {Vec fst; double offset; int length;}`.
`Model {Vec a, ad; int max_wgds = 2;}` — **only what you need now**. Later steps add fields.
**Type:** `types.hpp`.
**Test:** `tests/migration/test_05_types.cpp` (compile and run it as in [C++ lesson tests](#how)):

```cpp
// Step 5 lesson test: the shared names exist and behave as the plan says.
#include <cassert>
#include "medicc/fstengine/src/types.hpp"

int main() {
    // W is tropical: Times adds costs along a path, Plus keeps the cheaper path.
    assert(fst::Times(W(2), W(3)) == W(5));
    assert(fst::Plus(W(2), W(3)) == W(2));
    assert(W::Zero().Value() == infinity);  // "no path"
    assert(W::One().Value() == 0);          // "free"

    Message m;                               // empty acceptor, no pushed cost yet
    assert(m.fst.NumStates() == 0 && m.offset == 0 && m.length == 0);

    Model model;
    assert(model.max_wgds == 2);
    assert(model.a.NumStates() == 0 && model.ad.NumStates() == 0);  // filled by load_model (Step 10)
    assert(INF > 1000000);                   // NOT_FINAL in ancestral_parts.txt
}
```

## Step 6: `fst_operations.hpp` — strings become graphs

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/fst_operations.hpp`
* **Create in NEW:** `medicc/fstengine/src/fst_operations.hpp`
* **Test:** create `tests/migration/test_06_fst_operations.cpp`

**Problem.** The engine gets strings like `"1X2"`. OpenFST needs graphs and integer labels.
**Idea.** `label('0') = 1 … label('8') = 9`, `label('X') = 10` (0 stays "epsilon"). `symbol` goes back.
`linear("1X2")` = a graph that accepts only that string, at cost 0. `compatible(x, y)` throws if lengths or `X` positions differ.
`compose(a, b)` = a **lazy** `ComposeFst` (sort the right side's arcs with `ArcSortFst` first). `check(f)` throws on an OpenFST error.
**Type:** `fst_operations.hpp`.
**Test:** `tests/migration/test_06_fst_operations.cpp`:

```cpp
int main() {
    assert(label('0') == 1 && label('X') == 10 && symbol(9) == '8');
    Vec f = linear("1X2");
    assert(f.NumStates() == 4);
    assert(fst::ShortestDistance(f).Value() == 0);
    bool rejected = false;
    try { compatible("1X2", "12X"); } catch (const std::runtime_error &) { rejected = true; }
    assert(rejected);
}
```

## Step 7: `search.hpp` — shortest distance that keeps all ties

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/search.hpp`
* **Create in NEW:** `medicc/fstengine/src/search.hpp`
* **Test:** create `tests/migration/test_07_search.cpp`
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step07_1_search.hpp` — REF's `search.hpp` without A* (Heuristic, ComposeBudget).

**Problem.** You need the best cost through a lazy graph. For ancestors you need **every** best path, not one.
And you want to stop early when a search cannot beat a known cost (`cap`).
**Idea.** Use OpenFST's `ShortestDistance` with your own queue (`BoundQueue`, based on a shortest-first queue).
The queue says "empty" when the next state costs **more than** `cap`. (Strictly more: equal states hold more tied answers.)
After the search, keep each arc with `d(u) + w == d(v)` and each final with `d(u) + final == best`. `Connect` removes dead ends.
That graph holds **all** best paths. Return `Search {double cost; Vec tight;}`.
Also: `canonical(f)` (clean up: remove epsilons, determinize, minimize) and `choose(f)` (one shortest string).
**Type:** `search.hpp`.
**Test:** `tests/migration/test_07_search.cpp`:

```cpp
int main() {
    Vec f = linear("1"), other = linear("2");
    fst::Union(&f, other);
    auto answer = search(f, infinity, true);
    assert(answer.cost == 0);
    auto accepted = [&](const std::string &word) {
        return std::isfinite(fst::ShortestDistance(*compose(linear(word), answer.tight)).Value());
    };
    assert(accepted("1") && accepted("2") && !accepted("3"));   // both ties kept
    assert(!std::isfinite(search(f, -1, true).cost));           // cap too small
}
```

**Peek:** `REF/medicc/native/src/search.hpp`. REF's queue also has an A* part (`Priority`, `Heuristic`). Leave that out for now; it comes in Step 27.

## Step 8: `messages.hpp` — one edge, join and resolve

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/messages.hpp`
* **Create in NEW:** `medicc/fstengine/src/messages.hpp`
* **Test:** none yet (Step 11)
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step08_1_messages.hpp` — the simplest correct `join` / `resolve`: no splitting, no bounds.
  * `step08_2_check.cpp` — checker
  * `step08_3_golden.txt` — its data
  * `step08_4_optimum.txt` — its data

**Problem.** For a tree you need two operations: bottom-up **join** and top-down **resolve**.
**Idea.**
* `pull(model, child, k)` = the graph of all parents that can reach `child` with `k` WGDs:
  `A ∘ child`, then `AD ∘ …` `k` times, then project to the input side. All lazy.
* `join(model, left, right)`: for each `(k, j)` in `0..2 × 0..2`, compose `pull(left, k)` with `pull(right, j)`,
  search, add `k + j`. Keep the minimum. **Union** the tight graphs of every `(k, j)` that ties. Store cost in `offset`.
* `resolve(model, parent, child)`: for each `k`, compose `linear(parent)` with the edge graph, find the best child string; add `k` and the child's offset.

**Type:** `messages.hpp`.
**Test:** waits for Step 11 (it needs the model file loaded).
**Peek:** REF's `join`/`resolve` also call `split` and bounds. Leave those out. In REF the graph builder is `make_graph` in `astar.hpp`. You move yours there in Step 27.

## Step 9: `scoring.hpp` — the pair distance

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/scoring.hpp`
* **Create in NEW:** `medicc/fstengine/src/scoring.hpp`
* **Test:** none yet (Step 11)
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step09_1_scoring.hpp` — one whole-string search per WGD choice, capped at `best - k - j`.

**Problem.** The tree builder needs `T(x, y)` and `K(x, y)` for profile strings.
**Idea.** `fixed(model, x, y, k, j, directed)` = one search for one WGD choice. `score(model, x, y, directed)` = minimum over all choices, plus WGD costs.
Directed: `x` is the parent, so only the child side has edges. Symmetric: both sides, as in `join`.
**Type:** `scoring.hpp`.
**Test:** waits for Step 11.

## Step 10: `fstengine.cpp` — load the model, open a C door

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/native.cpp`
* **Create in NEW:** `medicc/fstengine/src/fstengine.cpp` (the build writes `medicc/fstengine/_fstengine.so`)
* **Test:** create `tests/migration/test_10_fstengine.cpp`
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step10_1_fstengine.cpp` — the C interface for Steps 8–11 only (no cache, history or message inspection).

**Problem.** Python cannot call C++ functions directly. And the model file must be read.
**Idea.** `#include` all headers once. `load_model(path)` reads your Step 4 file (add 1 to each label).
Plain C functions (`extern "C"`): `fstengine_load`, `fstengine_score`, `fstengine_join`, `fstengine_resolve`, `am_string`, `am_drop`, `am_free`,
`am_offset`, `am_error`. Never throw across the C door: catch, store the text in a `thread_local` string, return null or −1.
**Type:** `fstengine.cpp`. Build it by hand for now:

```bash
"${CXX:-c++}" -std=c++17 -O2 -shared -fPIC -I"$CONDA_PREFIX/include" medicc/fstengine/src/fstengine.cpp \
  -L"$CONDA_PREFIX/lib" -Wl,-rpath,"$CONDA_PREFIX/lib" -lfst -o medicc/fstengine/_fstengine.so
```

**Test:** `tests/migration/test_10_fstengine.cpp` (include `fstengine.cpp` itself):

```cpp
#include <cassert>
#include "medicc/fstengine/src/fstengine.cpp"
int main() {
    void *model = fstengine_load("medicc/objects/ancestral_parts.txt", 0);
    assert(model);
    assert(fstengine_score(model, "1X1", "2X2", 1) == 1);          // one WGD for the whole genome
    assert(!std::isfinite(fstengine_score(model, "0", "1", 1)));
    assert(fstengine_score(model, "0", "1", 0) == 1);
    void *a = am_string("1"), *b = am_string("2");
    void *joined = fstengine_join(model, a, b);
    assert(joined && am_offset(joined) == 1);
    am_drop(joined); am_drop(a); am_drop(b); am_free(model);
}
```

## Step 11: `medicc/fstengine/model.py` — Python wrapper, and the big check

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/model.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/__init__.py`
* **Create in NEW:**
  * `medicc/fstengine/__init__.py` (empty for now)
  * `medicc/fstengine/model.py`
* **Test:** create `tests/migration/test_11_fstengine_vs_oracle.py`
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step11_1_model.py` — REF's `model.py` minus `history`, `clear`, `_finish_row`, `am_*` inspection.

**Problem.** You want to call the engine from Python, and compare it with the oracle on all 81×81 pairs.
**Idea.** `ctypes`: find `_fstengine*.so` next to the file, declare each function's argument and return types.
`ModelConfig(no_wgd=False, total_copy_numbers=False)` (a small frozen dataclass).
`Model`: owns the engine pointer; `score`, `string`, `join`, `resolve`; `close()` and `with` support.
`Message`: owns one engine message; `close()`. Turn a null/−1 return into a Python exception with the error text.
**Type:** `touch medicc/fstengine/__init__.py`, then `medicc/fstengine/model.py`.
**Test:** `tests/migration/test_11_fstengine_vs_oracle.py` — **the milestone of this phase**:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import numpy as np
from medicc.fstengine.model import Model, ModelConfig
with np.load(ROOT / "medicc/test_data/two_bin_oracle.npz") as f:
    words, directed, kernel = f["words"].tolist(), f["directed"], f["undirected"]
with Model() as model:
    for i, x in enumerate(words):
        for j, y in enumerate(words):
            assert model.score(x, y, directed=True) == directed[i, j], (x, y)
            assert model.score(x, y) == kernel[i, j], (x, y)
    a, b = model.string("11"), model.string("22")
    joined = model.join(a, b)
    assert model.resolve("11", joined)[1] == model.resolve("22", joined)[1]  # both ties kept
    for m in (joined, a, b):
        m.close()
with Model(ModelConfig(no_wgd=True)) as model:
    assert model.score("1X1", "2X2", directed=True) == 2
print("PASS step 11: engine == oracle on all two-bin pairs")
```

If it fails: is it your model file (Step 4) or your engine? Try REF's `ancestral_parts.txt` **once, only to find out which**. Then fix your own.
Then write down how long the test takes. That is your first timing.

---

# <a id="phase-4"></a>Phase 4 — Plug it into MEDICC as the default

[↑ Contents](#contents)

**Theme:** MEDICC uses your engine by default. A custom `--fst PATH` still uses master's fstlib code.
There is no `--native` switch: we change master directly.

The engine is still slow here (Phase 5 makes it fast). So in this phase, run the small examples and the fast test groups.
Run the full suite after Phase 5.

## Step 12: `setup.py` — build the engine with the package

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/setup.py`
* **Edit in NEW:** `setup.py`
* **Test:** a build command, see below
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step12_1_setup.py` — master's `setup.py` + the fstengine `Extension` (REF's PGO build left out).

**Problem.** The hand build command (Step 10) is easy to forget.
**Idea.** Add a third `Extension("medicc.fstengine._fstengine", ["medicc/fstengine/src/fstengine.cpp"], ...)` next to the two fstlib ones.
C++17, `-O3`, link `fst`, same include/lib/rpath handling. It is loaded by ctypes, not imported.
**Test:** `rm -f medicc/fstengine/_fstengine*.so && python setup.py build_ext --inplace && python -B tests/migration/test_11_fstengine_vs_oracle.py`.

## Step 13: `setup.py` — ship the new files

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/pyproject.toml` (only its `packages` and `package-data`)
* **Edit in NEW:** `setup.py` (`pyproject.toml` stays as it is)
* **Test:** build a wheel and look inside, see below
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step13_1_setup.py` — Step 12 + `packages` / `package_data`.

**Problem.** `pip install .` would leave out `medicc.fstengine`, the `.hpp` files and `ancestral_parts.txt`.
**Idea.** In `setup.py`: add `'medicc.fstengine'` to `packages`; in `package_data` add `"objects/*.txt"` to `"medicc"` and a new entry `"medicc.fstengine": ["src/*.hpp", "src/*.cpp"]`.
The metadata stays in `setup.py`, as in master. REF moved all of it into `pyproject.toml` (`[project]`); that is a clean-up, not needed to build or ship.
**Test:**

```bash
pip wheel . --no-deps --no-build-isolation -w /tmp/wheel -q && python -c "import zipfile,glob; n=zipfile.ZipFile(glob.glob('/tmp/wheel/*.whl')[0]).namelist(); assert 'medicc/fstengine/model.py' in n and 'medicc/objects/ancestral_parts.txt' in n; print('PASS step 13')"
```

## Step 14: `medicc/fstengine/scheduler.py` — many pairs, many threads

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/scheduler.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/__init__.py`
* **Create in NEW:** `medicc/fstengine/scheduler.py`
* **Edit in NEW:** `medicc/fstengine/__init__.py`
* **Test:** create `tests/migration/test_14_scheduler.py`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step14_1_scheduler.py` — REF's scheduler minus shortening (Step 28) and `_finish_row` (Step 31).
  * `step14_2_init.py` — **same as REF**.

**Problem.** A tree needs all pair distances, and one join per inner node. One thread is slow.
**Idea.** `pairwise_distances(cn_str_dict, config, n_cores)` → a symmetric `DataFrame` in sample order.
`reconstruct(children, leaves, root, normal, config, n_cores)`: bottom-up joins when both children are ready, then top-down resolves.
**Each thread has its own `Model`** (a model has caches; it is not thread-safe). Close all models at the end.
**Type:** `scheduler.py`. Then put the exports in `medicc/fstengine/__init__.py`.
**Test:** `tests/migration/test_14_scheduler.py`:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import pandas as pd
from medicc.fstengine import ModelConfig, pairwise_distances, reconstruct
samples = {"b": "22", "a": "11"}
one = pairwise_distances(samples, ModelConfig(), n_cores=1)
two = pairwise_distances(samples, ModelConfig(), n_cores=2)
pd.testing.assert_frame_equal(one, two)
assert list(one.index) == ["b", "a"] and one.loc["b", "a"] == 1
results = [reconstruct({"r": ["a", "b"]}, samples, "r", "11", ModelConfig(), n_cores=n) for n in (1, 2)]
assert results[0] == results[1] == {"b": "22", "a": "11", "r": "11"}
print("PASS step 14")
```

## Step 15: `medicc/io.py` — the default model is the engine

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/io.py`
* **Edit in NEW:** `medicc/io.py`
* **Test:** create `tests/migration/test_15_io.py`
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step15_1_io.py` — REF's `read_fst` / `validate_input` changes only.

**Problem.** `read_fst()` builds master's old fstlib model.
**Idea.** `read_fst(no_wgd=False, total_copy_numbers=False, user_fst=None)`: with no `user_fst` it returns `ModelConfig(no_wgd, total_copy_numbers)`.
With `user_fst=PATH` it loads that fstlib FST, as master does. Allow a single tumour sample for the engine (`validate_input(..., min_samples=...)`).
`write_branch_lengths` leaves out the normal.
**Test:** `tests/migration/test_15_io.py`:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import fstlib
from medicc import io
from medicc.fstengine import ModelConfig
assert io.read_fst() == ModelConfig()
assert io.read_fst(no_wgd=True, total_copy_numbers=True) == ModelConfig(True, True)
assert isinstance(io.read_fst(user_fst=str(ROOT / "medicc/objects/wgd_asymm.fst")), fstlib.Fst)
print("PASS step 15")
```

## Step 16: `medicc/ancestors.py` — send engine work to the scheduler

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/ancestors.py`
* **Edit in NEW:** `medicc/ancestors.py`
* **Test:** create `tests/migration/test_16_ancestors.py`
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step16_1_ancestors.py` — **same as REF**.

**Idea.** If `fst` is a `ModelConfig`: turn the tree into `children/leaves/root/normal`, call `reconstruct`. Otherwise master's FSA code. Add `n_cores`.
**Test:** `tests/migration/test_16_ancestors.py`:

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
from io import StringIO
from Bio import Phylo
from medicc.ancestors import reconstruct_ancestors
from medicc.fstengine import ModelConfig
tree = Phylo.read(StringIO("(diploid,a,b)r;"), "newick")
result = reconstruct_ancestors(tree, {"diploid": "11", "a": "11", "b": "22"}, ModelConfig(), "diploid", n_cores=2)
assert result["r"] == "11" and result["b"] == "22"
print("PASS step 16")
```

## Step 17: `medicc/core.py` — the pipeline uses strings for the engine

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/core.py`
* **Edit in NEW:** `medicc/core.py`
* **Test:** create `tests/migration/test_17_core.py`; copy `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_data/meso5.tsv` and `meso5.new` into `medicc/test_data/`
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step17_1_core.py` — REF's engine path; events off until Phase 6, no NNI / FastME (Phase 7).

**Idea.** In `main`: if the model is a `ModelConfig`, use strings (`create_cn_str_dict`), engine distances, engine reconstruction, engine branch lengths (`update_branch_lengths` with directed engine scores), and turn strings back into a table (`create_df_from_cn_str_dict`). Reject `prune_weight > 0` (`_check_fstengine_options`). Keep the six return values. Keep master's FSA path for a custom FST.
**Events are off until Phase 6:** `reconstruct_events=True` raises `MEDICCError` (engine: "not available yet"; custom FST: never, it has no event labels). Master's event code needs the old `read_fst(n_wgd=..., wgd_x2=...)`, which Step 15 removed; Step 35 brings events back.
Not yet: `reconstructed_tree_length` (NNI, Steps 37–38), FastME (Steps 39–41). Keep `main`'s `chr_separator` and `wgd_x2` arguments for now (`bootstrap.py` and `medicc2` still pass them). Delete `detect_wgd` (it used the removed `read_fst` options).
Type it in two turns: (a) the string/table helpers, (b) `main`.
**Test:** `tests/migration/test_17_core.py` — take `meso5.tsv` and `meso5.new` from REF (raw input data, allowed):

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import medicc
frame = medicc.io.read_and_parse_input_data(ROOT / "medicc/test_data/meso5.tsv")
tree = medicc.io.import_tree(ROOT / "medicc/test_data/meso5.new")
out = medicc.main(frame, medicc.io.read_fst(), input_tree=tree, n_cores=2, reconstruct_events=False)
assert out[3].total_branch_length() == 67
print("PASS step 17")
```

## Step 18: `medicc/__init__.py` — import `medicc.fstengine`

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/__init__.py`
* **Edit in NEW:** `medicc/__init__.py`
* **Test:** a one-line check, see below
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step18_1_init.py` — one line (`import medicc.fstengine`); REF's `import medicc.nni` is Phase 7.

One line. **Test:** `python -c "import medicc; medicc.fstengine.ModelConfig()"`.

## Step 19: `medicc2` — the CLI uses the engine

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc2`
* **Edit in NEW:** `medicc2`
* **Test:** two CLI runs, see below
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step19_1_medicc2` — REF's CLI changes minus events / NNI / FastME options.

**Idea.** By default call `read_fst(no_wgd=..., total_copy_numbers=...)`. `--fst PATH` = custom fstlib model.
`--prune-weight > 0` and `--events` with the engine fail early with a clear message (events: "not available yet", until Step 35). `--wgd-x2` only logs that it has no effect. Pass `normal_name` to `write_branch_lengths`. Keep all other options.
**Test:**

```bash
python ./medicc2 examples/simple_example/simple_example.tsv /tmp/fstengine_out --plot none --no-plot-tree
python ./medicc2 examples/simple_example/simple_example.tsv /tmp/fst_out --fst medicc/objects/wgd_asymm.fst --plot none --no-plot-tree
```

Both run. The second one must give master's old numbers.

## Step 20: `medicc/test_fsts.py` — pin the old numbers to the old model

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_fsts.py`
* **Edit in NEW:** `medicc/test_fsts.py`
* **Test:** pytest, see below
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step20_1_test_fsts.py` — **same as REF**.

**Problem.** These tests check master's old model numbers. They now get the engine by default.
**Idea.** Load the old model **explicitly** (`read_fst(user_fst=".../wgd_asymm.fst")`). **Never** change an expected number here.
**Test:** `python -m pytest medicc/test_fsts.py -q`.

## Step 21: `medicc/test_medicc.py` — expected changes, listed

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_medicc.py`
* **Edit in NEW:** `medicc/test_medicc.py`
* **Test:** pytest, see below
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step21_1_test_medicc.py` — REF's changes minus the Phase 6/7 tests (events numbers, `fastme` markers).

**Problem.** Some integration tests check old default outputs.
**Idea.** In Phase 4 only one change: `test_medicc_distance_speed_up` calls `calc_MED_distance`, which needs an fstlib FST, so it loads `medicc/objects/wgd_asymm.fst` explicitly (`read_fst(user_fst=...)`).
All other tests here run `medicc2 --events`, which is off until Step 35. Their numbers (REF: `is_gain` 176, `is_loss` 210 for `testing_example`) and the rule below come back in Step 35.
For each test that fails: is it a **format** difference (accept) or a **meaning** difference (the new model, on purpose)?
Compare the new number with REF's result for the same input (same model, so it should match).
Write each changed number in the commit message: test name, old value, new value, why.
**Test (Phase 4):** `python -m pytest medicc/test_medicc.py -q -k '(help_box or distance_speed_up or bootstrap) and not ipynb' --timeout=900`.

**Milestone:** MEDICC runs your engine by default, on real data (without events until Phase 6).

---

# <a id="phase-5"></a>Phase 5 — Make it fast, without changing one answer

[↑ Contents](#contents)

**Theme:** add speed tricks in the order they were really added. After **each** step:
1. `python -B tests/migration/test_11_fstengine_vs_oracle.py` passes (same answers).
2. `python -B tests/migration/bench.py` — write down the time. Did it get faster? If not, say why.

**Where A\* is used (final design, REF commit `a0ff789`):**
* **Pair distances** (`score`, not directed): A\* with suffix potentials, inside the pair filter (Step 27).
* **Joins, resolves, directed scores:** plain bounded Dijkstra. No A\*.

The real history first tried A\* for **all** searches, with a guess from a small "quotient" graph.
Building that small graph cost more time than it saved. Codex removed it in `a0ff789`. You skip it.

## Step 22: `tests/migration/bench.py` — measure first

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/tools/benchmark_native.py` (closest match; REF's benchmark)
* **Create in NEW:** `tests/migration/bench.py`
* **Test:** run it, see below
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step22_1_bench.py` — new (REF's `tools/benchmark_native.py` is a PGO benchmark of the finished engine). Default input: meso5 cut to 4 chromosomes, because the Phase 4 engine needs minutes for one full pair; then `--chromosomes 0`, and after Step 26 also `--input examples/gundem_et_al_2015/PTX010_input_df.tsv`. Distances and tree length must stay the same; ancestral profiles may switch to another optimal tie (a note, not an error).

**Problem.** You cannot say "faster" without a number.
**Idea.** Time three things on a real example with 1 core: the full pairwise distance matrix, one fixed-tree reconstruction (`meso5`), and the slowest single pair you find. Print the times.
Save the results of the first run (distances, tree length) and check that later runs give the **same** numbers.
**Test:** it runs and prints times. Commit it with your first numbers in the commit message.

## Step 23: `messages.hpp` (+ `fst_operations.hpp`, `scoring.hpp`) — split at chromosomes

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/messages.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/fst_operations.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/scoring.hpp`
* **Edit in NEW:**
  * `medicc/fstengine/src/messages.hpp`
  * `medicc/fstengine/src/fst_operations.hpp`
  * `medicc/fstengine/src/scoring.hpp`
* **Test:** `test_11` + bench; create `tests/migration/test_23_split.cpp`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step23_1_fst_operations.hpp` — final (= REF).
  * `step23_2_messages.hpp` — split + join / resolve chromosome by chromosome, no bounds.
  * `step23_3_scoring.hpp` — split at X + drop repeated columns, no cache or bounds.
  * `step23_4_test_split.cpp` — test
* **Order** (follow the `>>> Step 23` markers in each reference):
  1. `fst_operations.hpp`: add `Layers` and `layers()` (one block).
  2. `messages.hpp`: the `#include`s, `slice()` and `split()`, then `join()` and `resolve()` work chromosome by chromosome.
  3. `scoring.hpp`: `score()` cuts the strings at `X`, drops repeated columns, sorts the pieces.
  4. Build (`python setup.py build_ext --inplace`), then `python -B tests/migration/test_11_fstengine_vs_oracle.py`.
  5. Create `tests/migration/test_23_split.cpp`; run `./test_fstengine.sh 23`.
  6. Bench: `python -B tests/migration/bench.py` (same answers), then `--chromosomes 0` once to save all of meso5.

**Problem.** A long profile gives one huge search. But `A` and `AD` restart at each `X`.
**Idea.** For a **fixed** WGD choice, costs add over chromosomes. So search each chromosome alone and add.
Never choose the WGD count per chromosome: one WGD count for the whole genome.
For messages: cut after an `X` only when **both** messages have exactly one state there (`layers`, `slice`, `split`). Otherwise the pieces are linked.
Score the shortest chromosomes first: a cheap piece fills the budget early and stops hopeless WGD choices sooner.
**Hooks:** `layers` goes in `fst_operations.hpp`; `scoring.hpp::score` splits strings at `X`.
**Test:** `test_11` + bench, plus `tests/migration/test_23_split.cpp`:

```cpp
int main() {
    Message a{linear("1X2"), 0, 3}, b{linear("2X3"), 0, 3};
    auto chromosomes = split(a, b);
    assert(chromosomes.size() == 2);
    assert(chromosomes[0].first.length == 2 && chromosomes[1].first.length == 1);
}
```

Also test empty chromosomes: `"1XX2"`.

## Step 24: `bounds.hpp` (new, small) — remember exact pair scores

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/bounds.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/types.hpp`
* **Create in NEW:** `medicc/fstengine/src/bounds.hpp`
* **Edit in NEW:**
  * `medicc/fstengine/src/types.hpp`
  * `medicc/fstengine/src/scoring.hpp`
  * `medicc/fstengine/src/fstengine.cpp` (`#include "bounds.hpp"`, `fstengine_clear`)
  * `medicc/fstengine/model.py`
  * `medicc/fstengine/scheduler.py`
* **Test:** `test_11` + bench; create `tests/migration/test_24_cache.cpp`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step24_1_types.hpp`
  * `step24_2_bounds.hpp` — `score_key` + `cache_score` without a size limit.
  * `step24_3_scoring.hpp`
  * `step24_4_fstengine.cpp` — + `fstengine_clear`.
  * `step24_5_model.py` — + `clear()`.
  * `step24_6_scheduler.py` — `model.clear()` after each row.
  * `step24_7_test_cache.cpp` — test
* **Order** (follow the `>>> Step 24` markers):
  1. `types.hpp`: `Model` gets `chromosome_scores`.
  2. `bounds.hpp` (new): `score_key()` and `cache_score()`.
  3. `scoring.hpp`: `#include "bounds.hpp"`; `fixed()` swaps `x > y` and uses the cache.
  4. `fstengine.cpp`: `#include "bounds.hpp"` and `fstengine_clear()`. Build (`python setup.py build_ext --inplace`), then `python -B tests/migration/test_11_fstengine_vs_oracle.py`.
  5. `model.py`: `fstengine_clear` in the signatures, `Model.clear()`.
  6. `scheduler.py`: `model.clear()` after each row.
  7. Create `tests/migration/test_24_cache.cpp`; run `./test_fstengine.sh 24`. Then the bench.

**Problem.** The same chromosome pairs come back again and again in a distance matrix.
**Idea.** A cache in `Model`: key = `(x, y, k, j, directed)` → cost (`score_key`, `cached_score`). `fstengine_clear` empties it.
**Careful:** store only a **finished** result. A search that stopped at `cap` did not prove "impossible".
For now the cache has no size limit, and the scheduler clears it after each row. Step 31 changes this.
**Test:** `test_11` + bench. Add a test that scores with a small `cap` first, then without, and gets the right answer.

## Step 25: `tools/generate_chromosome_bound.py` — a table of boundary costs

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/tools/generate_chromosome_bound.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/chromosome_constants.hpp`
* **Create in NEW:**
  * `tools/generate_chromosome_bound.py`
  * `medicc/fstengine/src/chromosome_constants.hpp` (the second one is written by the first)
* **Test:** run twice + `cmp`, see below
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step25_1_generate_chromosome_bound.py` — **same as REF** (output path only).
  * `step25_2_chromosome_constants.hpp` — **byte-identical to REF** (generated; you make it with the script).
* **Order:**
  1. Type `tools/generate_chromosome_bound.py`.
  2. Run it: it writes `medicc/fstengine/src/chromosome_constants.hpp`. Nothing includes it yet (Step 26 does).
  3. Run it again and check that the file did not change, then `cmp` with REF's (see Test).

**Problem.** For bounds you need the cheapest possible cost between two neighbouring columns, for each WGD pair `(k_left, k_right)` (9 pairs).
**Idea.** Compute it once in Python (min-plus over the copy-number transitions). Write it as C++ constants into `medicc/fstengine/src/chromosome_constants.hpp`. The WGD charge is **not** in the table.
**Test:** run it twice; the output is the same. Then compare once with REF's header: `cmp medicc/fstengine/src/chromosome_constants.hpp ../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/chromosome_constants.hpp`.

## Step 26: `bounds.hpp` — upper and lower bounds

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/bounds.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/scoring.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/messages.hpp`
* **Edit in NEW:**
  * `medicc/fstengine/src/bounds.hpp`
  * `medicc/fstengine/src/scoring.hpp`
  * `medicc/fstengine/src/messages.hpp`
* **Test:** `test_11` + bench; create `tests/migration/test_26_bounds.cpp`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step26_1_bounds.hpp` — REF minus the cache size limit.
  * `step26_2_messages.hpp` — `join` / `resolve` **same as REF**.
  * `step26_3_scoring.hpp` — REF's `score` with `room = min(best - other, upper)`, no certify.
  * `step26_4_test_bounds.cpp` — test
* **Order** (follow the `>>> Step 26` markers):
  1. `bounds.hpp`: the `#include`s (with `chromosome_constants.hpp` from Step 25), then the one big block:
     `cached_score`, `upper_bound_no_wgd` / `doubled` / `upper_bound_with_wgd`, `lower_bound_with_wgd` / `lower_bound_message`, `ChromosomeBounds`,
     `message_bounds`, `branch_order`. It builds now; nothing uses it yet.
  2. `messages.hpp`: `#include "bounds.hpp"`; `join()` and `resolve()` use the bounds.
  3. `scoring.hpp`: `score()` computes the bounds per piece and tries WGD choices in `branch_order`.
  4. Build (`python setup.py build_ext --inplace`), then `python -B tests/migration/test_11_fstengine_vs_oracle.py`.
  5. Create `tests/migration/test_26_bounds.cpp`; run `./test_fstengine.sh 26`. Then the bench.

**Problem.** The search does not know early that a WGD choice is hopeless.
**Idea.**
* Upper bound: build **one** valid history by hand (`upper_bound_no_wgd`, `doubled`, `upper_bound_with_wgd`). Its cost is a cap for the search.
* Lower bound: the boundary table (`lower_bound_with_wgd`, `lower_bound_message`).
* `branch_order`: try WGD choices from the lowest lower bound. Skip a choice whose lower bound is worse than the best found. In a **join**, skip only **strictly** worse choices (keep ties).
* If lower bound = upper bound, the answer is known. Cache it and do not search.

**Test:** `test_11` + bench, plus `tests/migration/test_26_bounds.cpp`:

```cpp
int main() {
    assert(doubled("5X3", 1) == "8X6");
    assert(upper_bound_no_wgd("22", "11") == 1);
    assert(upper_bound_no_wgd("2X2", "1X1") == 2);
    assert(!std::isfinite(upper_bound_no_wgd("0", "1")));
}
```

## Step 27: `pair_filter.hpp` + `astar.hpp` — A\* for pairs, and drop arcs that are too expensive

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/pair_filter.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/astar.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/search.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/messages.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/types.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/scoring.hpp`
* **Create in NEW:**
  * `medicc/fstengine/src/pair_filter.hpp`
  * `medicc/fstengine/src/astar.hpp`
* **Edit in NEW:**
  * `medicc/fstengine/src/search.hpp`
  * `medicc/fstengine/src/messages.hpp`
  * `medicc/fstengine/src/types.hpp`
  * `medicc/fstengine/src/scoring.hpp`
  * `medicc/fstengine/src/fstengine.cpp` (`#include` the two new headers)
* **Test:** `test_11` + bench; create `tests/migration/test_27_astar.cpp`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step27_1_types.hpp`
  * `step27_2_astar.hpp` — final (= REF).
  * `step27_3_pair_filter.hpp` — REF with the default matcher / filter (Step 30 changes two lines).
  * `step27_4_search.hpp` — your Step 7 file + A*; final (= REF).
  * `step27_5_messages.hpp` — final (= REF).
  * `step27_6_scoring.hpp`
  * `step27_7_fstengine.cpp` — + `a_even`.
  * `step27_8_test_astar.cpp` — test
* **Order** (follow the `>>> Step 27` / `--- Step 27` markers; the include order is
  `types` → `fst_operations` → `astar` → `pair_filter` → `search` → `bounds` → `messages` → `scoring`):
  1. `types.hpp`: declare `struct SuffixData;`; `Model` gets `a_even` and `suffix_cache`.
  2. `astar.hpp` (new): `Heuristic`, and **move** `branch_graph` / `make_graph` here from `messages.hpp`
     (copy them now, delete them from `messages.hpp` in item 5).
  3. `pair_filter.hpp` (new): `ComposeBudget`, `SuffixData`, `CostComposeFilter`, `make_pair_graph`.
  4. `search.hpp`: `#include "astar.hpp"` and `"pair_filter.hpp"`; the queue takes `Heuristic*` and
     `ComposeBudget*`; `search()` gets the two extra arguments (default `nullptr` = plain Dijkstra);
     de-duplicate `settled` at the end.
  5. `messages.hpp`: delete `branch_graph` / `make_graph` and `#include <fst/project.h>`; `#include "astar.hpp"`.
     Build now (`python setup.py build_ext --inplace`) and run `python -B tests/migration/test_11_fstengine_vs_oracle.py`:
     nothing uses A* yet, so the answers must not change.
  6. `scoring.hpp`: the two `#include`s; `fixed()` uses `make_pair_graph` when not directed.
  7. `fstengine.cpp`: the two `#include`s, build `a_even` in `load_model()`, clear `suffix_cache` in `fstengine_clear()`.
  8. Build, then `python -B tests/migration/test_11_fstengine_vs_oracle.py`.
  9. Create `tests/migration/test_27_astar.cpp`; run `./test_fstengine.sh 27`. Then the bench
     (a note about other ancestral profiles is expected here: another tie, same tree length).

**Problem.** For a pair, OpenFST still builds composition states that cannot fit the cap. Dijkstra also looks at states that cannot lead to a cheap answer.
**Idea.**
* **Suffix potentials.** For each CN string, compose it with `A` once (or with `a_even`: after a WGD every CN is even). Compute forward and backward distances on that small graph. The backward distance is a lower bound on "cost left" (`SuffixData`, cached per string in `suffix_cache`).
* **A\*.** The search orders states by `g + h`: cost so far plus the guess of cost left. `h` = left suffix + right suffix. The guess is never too high, so the answer stays exact.
* **Filter.** A custom `ComposeFilter` (`CostComposeFilter`) sees the current cap (`ComposeBudget`). It drops an arc when prefix + arc + suffix is above the cap, **before** OpenFST makes the state. `make_pair_graph` builds the filtered graph.
* Only for pair scores. Joins, resolves and directed scores stay plain Dijkstra.

**Hooks:**
* `search.hpp`: the queue takes an optional `Heuristic*` (`Priority` = `g + h`) and an optional `ComposeBudget*`. Null = Dijkstra, as before.
* `astar.hpp` (new, small): `Heuristic` (a function `evaluate` plus a cache of its values). Move your graph builder from `messages.hpp` here as `make_graph` (only `compose`, no heuristic).
* `Model` gets `a_even` and `suffix_cache`. `scoring.hpp::fixed` uses `make_pair_graph` when not directed.
* `search.hpp`: switch on the de-duplication of `settled` (`std::sort` + `std::unique` + `erase`). With A*, OpenFST can
  dequeue a state twice (it re-enqueues a state whose distance improves later); without it, `tight` gets duplicate states.

**Test:** `test_11` + bench, plus `tests/migration/test_27_astar.cpp`:

```cpp
int main() {
    Heuristic h;
    int calls = 0;
    h.evaluate = [&](int s) { ++calls; return double(s); };
    assert(h(2) == 2 && h(2) == 2 && calls == 1);   // guesses are cached
}
```

This is where the big speed-up came in the real history.

## Step 28: `medicc/fstengine/shortening.py` — drop columns that never change

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/shortening.py`
* **Create in NEW:** `medicc/fstengine/shortening.py`
* **Edit in NEW:** `medicc/fstengine/scheduler.py`
* **Test:** create `tests/migration/test_28_shortening.py`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step28_1_shortening.py` — **same as REF**.
  * `step28_3_scheduler.py`
  * `step28_2_test_shortening.py` — test
* **Order:**
  1. `shortening.py` (new): `prepare()` and `pair()`.
  2. Create `tests/migration/test_28_shortening.py`; run `python -B tests/migration/test_28_shortening.py`.
  3. `scheduler.py` (follow the `>>> Step 28` markers): import `shortening`, `prepare` each sample once, score `pair(...)`.
  4. `python -B tests/migration/test_11_fstengine_vs_oracle.py`, then the bench. No build needed: only Python changed.

**Problem.** In a pair, many columns are the same as their neighbour in **both** profiles.
**Idea.** `prepare(profile)` marks where each profile changes (once per sample). `pair(left, right)` keeps only columns where **either** changes, and always keeps `X`. Only for pair distances. Hook: the scheduler uses it.
**Test:** `tests/migration/test_28_shortening.py`:

```python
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
```

## Step 29: `scoring.hpp` — prove a known answer instead of finding it again

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/scoring.hpp`
* **Edit in NEW:** `medicc/fstengine/src/scoring.hpp`
* **Test:** `test_11` + bench; create `tests/migration/test_29_certify.cpp`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step29_1_scoring.hpp` — scalar score with certified bounds. Step 32 adds the optimal WGD count.
  * `step29_2_test_certify.cpp` — test
* **Order** (follow the `>>> Step 29` markers): `greedy_pair()` first, then `fixed()`, then `room` and the
  certify block in `score()`. Build, `test_11`, create the test and run `./test_fstengine.sh 29`, bench.

**Problem.** Often the upper bound from Step 26 is already the true answer. The search still works hard to find that same cost again.
**Idea.** Costs are whole numbers. So ask a smaller question: "Is there a path that is **strictly cheaper**?"
* In `score`: search with `room = min(best - other - 1, upper - 1)`.
  If the search finds nothing and `room == upper - 1`, then `upper` is the exact answer. Cache it.
* In `fixed` (pairs only): `greedy_pair` walks the filtered graph once, always taking the arc with the smallest `weight + h`.
  It gives one complete path = a feasible cost. Set `cap = min(cap, feasible - 1)` and search only for cheaper paths. Answer = `min(feasible, search result)`.
* **Careful:** the greedy cost is an upper bound, never the answer by itself. Do not set `active_g` from a greedy path: a greedy prefix is not a shortest path.

**Test:** `test_11` + bench, plus `tests/migration/test_29_certify.cpp`: load the model, check `score("22", "11", false) == 1`, and check that `fixed(..., cap = 0)` returns infinity and is **not** cached.

## Step 30: `pair_filter.hpp` — a simpler composition filter

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/pair_filter.hpp`
* **Edit in NEW:** `medicc/fstengine/src/pair_filter.hpp`
* **Test:** `test_11` + bench
* **Reference:** `../medicc-full-fst-lloh-wgd2-capped-x2/reference/step30_1_pair_filter.hpp` — final (= REF).

**Problem.** OpenFST's default composition filter tracks epsilon (empty-label) moves. Pair graphs have **no** epsilon arcs: every arc reads one symbol on each side. That tracking is wasted work.
**Idea.** Base `CostComposeFilter` on `fst::NullComposeFilter<fst::SortedMatcher<Fst>>`, with a matching `GenericComposeStateTable` (`PairMatcher`, `PairFilter`, `PairStateTable`). Only the pair graph changes.
**Test:** `test_11` + bench. Small change, small gain. Write down the number.

## Step 31: `bounds.hpp` + `scheduler.py` — keep the score cache across rows, with a size limit

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/bounds.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/native.cpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/scheduler.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/model.py`
* **Edit in NEW:**
  * `medicc/fstengine/src/types.hpp`
  * `medicc/fstengine/src/bounds.hpp`
  * `medicc/fstengine/src/fstengine.cpp`
  * `medicc/fstengine/model.py`
  * `medicc/fstengine/scheduler.py`
* **Test:** `test_11` + bench; create `tests/migration/test_31_cache.py`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`):
  * `step31_1_types.hpp` — REF minus `loss` / `gain` / `doubling` (Phase 6).
  * `step31_2_bounds.hpp` — bounded cache. Step 32 extends `branch_order`.
  * `step31_3_fstengine.cpp` — + `fstengine_finish_row`.
  * `step31_4_model.py` — + `_finish_row()`.
  * `step31_5_scheduler.py` — final (= REF).
  * `step31_6_test_cache.py` — test
* **Order** (follow the `>>> Step 31` markers):
  1. `types.hpp`: `Model` gets `score_key_bytes`.
  2. `bounds.hpp`: `cache_score()` gets the size limit.
  3. `fstengine.cpp`: `fstengine_finish_row()`; `fstengine_clear()` also resets `score_key_bytes`. Build, then `python -B tests/migration/test_11_fstengine_vs_oracle.py`.
  4. `model.py`: `fstengine_finish_row` in the signatures, `Model._finish_row()`.
  5. `scheduler.py`: `model._finish_row()` instead of `model.clear()`.
  6. Create `tests/migration/test_31_cache.py`; run it. Then the bench and the phase check below.

**Problem.** Step 24 clears the cache after each matrix row. But the next row asks many of the same chromosome pairs.
If you keep it forever, memory grows without limit.
**Idea.**
* `cache_score(m, key, value)`: at most 65536 entries and 8 MiB of key text (`score_key_bytes`). When full, clear all and start again. Clearing only forgets exact answers; it never changes a result.
* `fstengine_finish_row`: clear only `suffix_cache` (the big per-string FSTs). Keep `chromosome_scores`. `fstengine_clear` still clears everything.
* `Model._finish_row()` in `model.py`. The scheduler calls it after each row instead of `clear()`.

**Test:** `test_11` + bench, plus `tests/migration/test_31_cache.py`:

```python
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
```

**Phase check:** compare your bench numbers from Step 22 and now.
Then run the full suite once: `python -m pytest medicc/test_fsts.py medicc/test_medicc.py -q -k 'not ipynb' --timeout=900` (this includes the slow `gundem` tests).

---

# <a id="phase-6"></a>Phase 6 — Tell the story: event histories

[↑ Contents](#contents)

**Theme:** a distance is a number. Users also want to know **what happened**: which losses, gains and WGDs, where.

## Step 32: Save each reconstructed branch’s WGD count

The downward pass resolves the internal copy-number profiles. Once both endpoints are fixed, `update_branch_lengths` already scores each directed edge, including edges to observed leaves. Save the number of WGDs that attains that score during this pass. If a gain and a WGD are equally cheap, the edge gets the smaller WGD count.

**Files** (paths from NEW’s root, with the corresponding files in REF’s `reference/` folder)

| Edit or create in NEW | Reference snapshot |
|---|---|
| `medicc/fstengine/src/bounds.hpp` | `step32_1_bounds.hpp` |
| `medicc/fstengine/src/scoring.hpp` | `step32_2_scoring.hpp` |
| `medicc/fstengine/src/fstengine.cpp` | `step32_3_fstengine.cpp` |
| `medicc/fstengine/model.py` | `step32_4_model.py` |
| `medicc/core.py` | `step32_5_core.py` |
| `tests/migration/test_32_branch_wgds.py` | `step32_6_test_branch_wgds.py` |

**Order**

1. In `branch_order`, retain the WGD count of the best feasible upper bound. In directed `score`, keep the fewest WGDs among all solutions attaining the minimum, even when the initial bound already proves the optimum.
2. Expose `fstengine_branch_score` and wrap it as `Model.branch_score(parent, child)`. It returns `(score, wgd_count)`, or `(inf, None)` if the child is unreachable.
3. In `core.py`, use this result to assign the branch length and set `final_tree.branch_wgd_counts[(parent, child)]`. Include zero counts and keep the normal-to-tumour edge in evolutionary direction.

**Test** Run the lesson before installing any Step 33 files.

```bash
python setup.py build_ext --inplace
python -B tests/migration/test_32_branch_wgds.py
```

With events disabled, the fixed tree gives zero on `diploid → internal_1`, one on `internal_1 → internal_2` and two on `internal_2 → leaf8`. The test also covers a score tie, an unreachable child and a no-WGD model. Step 48 uses this map for the default CLI report.

## Step 33: Trace one optimal history in C++

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/search.hpp` (`BoundQueue`; unchanged)
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/bounds.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/scoring.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/history.hpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/native.cpp`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/src/types.hpp`
* **Create in NEW:** `medicc/fstengine/src/history.hpp`
* **Edit in NEW:**
  * `medicc/fstengine/src/types.hpp` (`Model` gets `loss`, `gain`, `doubling`)
  * `medicc/fstengine/src/fstengine.cpp` (expose both history entry points)
* **Test:** create `tests/migration/test_33_history.cpp`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`)
  * `step33_1_types.hpp`
  * `step33_2_history.hpp`
  * `step33_3_fstengine.cpp`
  * `step33_4_test_history.cpp`
* **Order**
  1. `types.hpp` adds `loss`, `gain` and `doubling` to `Model`.
  2. In `history.hpp`, record each bin's history in the output labels. `history_symbols()` starts a `SymbolTable` with `<eps>` and the ten one-character labels used by `linear(y)`. `PrependInput` is an `ArcMapFst` mapper. It looks up the arc's output string, puts the arc's input symbol in front, and stores the result as a new symbol id in the output label. Input labels stay unchanged, so the composition above still matches as before. `compose_history(left, right, symbols)` = `compose(left, annotated right)`.
  3. `chromosome_history_path` composes the stages onto `linear(y)` from the back with `compose_history`, then pins `x` with a plain `compose`. It runs one `fst::ShortestPath` with a `BoundQueue` capped at the remaining cost, and returns the cost and the one-path FST with the symbol table attached. `append_chromosome` reads each arc's output string: character `i` is the bin's CN after stage `i`, and the last character repeats `y`. It checks the endpoints against `x` and `y`.
  4. `history_from_score` uses the score and count from Step 32. The stages are `loss, gain` followed by `doubling, loss, gain` once per WGD, so `A` is never split afterwards. Subtract the genome-wide WGD charge once, then subtract each chromosome's path cost and check the remainder is zero. Standalone history calls score the profiles first and use the same tracer. `astar.hpp` and `search.hpp` stay unchanged.
  5. `fstengine.cpp` includes `history.hpp` after scoring and bounds. Load `L_LOH` and `G` from the existing parts file, build the one-state capped doubling FST in C++, and expose `fstengine_history` and `fstengine_history_from_score`.
  6. `test_33_history.cpp` checks that splitting preserves empty chromosomes and that both C entry points return the same expected WGD history for a saved score and count. It also checks one label directly: `chromosome_history_path("1", "3", {D, A})` costs 1, and its single arc reads `1 : "233"`. Run `./test_fstengine.sh 33`.

**Idea.** Step 32 fixes how many genome doublings belong to the edge. Step 33 uses that count to choose the sequence of loss, gain and doubling passes. Each pass is a stage. Each composition copies its right side's input into the output label, so after the last one an output label spells a bin's CN after every pass. One bounded shortest path then gives the whole chromosome history. No composition state tuples, label DP or extra searches are needed, and the searched states are the same as without the labels. The output starts with the score, followed by one `type<TAB>before<TAB>after` line per stage. Keep empty chromosomes (`chromosome_words("1XX2X") == {"1","","2",""}`).

## Step 34: `medicc/fstengine/model.py` — `Model.history`

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/native/model.py`
* **Edit in NEW:** `medicc/fstengine/model.py`
* **Test:** create `tests/migration/test_34_history.py`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`)
  * `step34_1_model.py`
  * `step34_2_test_history.py`
* **Order**
  1. Wrap the two history entry points. `Model.history(parent, child, branch_score=...)` takes the result for the same profiles and model. Keep the two-argument call for standalone use. Test that both paths return the same score and ordered stages.
  2. `test_34_history.py` checks stage continuity and the no-WGD model. Rebuild with `python setup.py build_ext --inplace`, then run `python -B tests/migration/test_34_history.py` and the Step 11 oracle.

Returns `(score, stages)`, each stage a dict `type, before, after`.
**Test:**

```python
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
    assert sum(s["type"] == "wgd" for s in stages) == 1
with Model(ModelConfig(no_wgd=True)) as model:
    cost, stages = model.history("1X1", "2X2")
    assert cost == 2
    assert all(s["type"] != "wgd" for s in stages)
print("PASS step 34")
```

## Step 35: `medicc/event_reconstruction.py` — stages become events

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/event_reconstruction.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/core.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc2`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_medicc.py`
* **Edit in NEW:** `medicc/event_reconstruction.py`, `medicc/core.py`, `medicc2`, `medicc/test_medicc.py`
* **Test:** create `tests/migration/test_35_events.py`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`)
  * `step35_1_event_reconstruction.py`
  * `step35_2_core.py`
  * `step35_3_medicc2`
  * `step35_4_test_medicc.py`
  * `step35_5_test_events.py`
* **Order**
  1. `event_reconstruction.py` turns each stage into ordered event rows and preserves distinct WGD events in the BED overlap output.
  2. In `core.py`, pass the branch counts saved in Step 32 and the resolved model config to event reconstruction. For each edge, supply its branch length and count to `Model.history`. Cover counts of zero and the standalone fallback. Verify that a full `--events` run succeeds when the entry point that re-scores profiles is disabled in the test.
  3. `medicc2` enables `--events` for the built-in model.
  4. `test_medicc.py` updates the event expectations from Step 21.
  5. `test_35_events.py` checks the fixed meso5 tree. Run `python -B tests/migration/test_35_events.py` and the integration tests below.

**Idea.** Split each loss/gain stage into unit interval events (`_unit_intervals`, `_fstengine_stage_events`). A WGD stage = one genome-wide event.
Check: replaying the events gives the child, and the number of events = branch length.
Also fix: two WGDs with the same index must both stay in the BED overlap output.
**Integration test.** Run `python -m pytest medicc/test_medicc.py -q -k 'not gundem and not ipynb'` to check the event numbers from Step 21.
**Test:**

```python
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import medicc
frame = medicc.io.read_and_parse_input_data(ROOT / "medicc/test_data/meso5.tsv")
tree = medicc.io.import_tree(ROOT / "medicc/test_data/meso5.new")
_, _, _, tree, _, events = medicc.main(frame, medicc.io.read_fst(), input_tree=tree, reconstruct_events=True)
assert len(events) == tree.total_branch_length() == 67
branches = events.index.get_level_values("sample_id")
for node in tree.find_clades():
    if node.name not in (None, "diploid"):
        assert (branches == node.name).sum() == node.branch_length
print("PASS step 35")
```

## Step 36: `medicc/bootstrap.py` — same settings in every resample

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/bootstrap.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc2`
* **Edit in NEW:** `medicc/bootstrap.py`, `medicc2`
* **Test:** create `tests/migration/test_36_bootstrap.py`
* **Reference** (in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`)
  * `step36_1_bootstrap.py`
  * `step36_2_medicc2`
  * `step36_3_test_bootstrap.py`
* **Order**
  1. `bootstrap.py` accepts the selected model as `fst` and validates the run count.
  2. `medicc2` passes the model from the main run and validates `--bootstrap-nr` before starting the analysis.
  3. `test_36_bootstrap.py` checks that four runs are rejected and that a five-run job with two workers and an explicit model counts all five resamples. Run `python -B tests/migration/test_36_bootstrap.py`.

Each resample uses the same model and normal name as the original analysis. The model carries the no-WGD choice. This phase uses NJ for every inferred tree, and Phase 7 passes the tree method and FastME executable through the same call.

---

# <a id="phase-7"></a>Phase 7 — Better trees: NNI and FastME

[↑ Contents](#contents)

**Theme:** the engine gives good distances. Now get better tree shapes from them.

## Step 37: `medicc/nni.py` — try nearby trees

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/nni.py`
* **Create in NEW:** `medicc/nni.py`
* **Test:** create `tests/migration/test_37_nni.py`

**Problem.** NJ gives one tree. A neighbour tree can be shorter.
**Idea.** `nni_neighbours(tree)`: at each inner edge, swap a subtree across it (2 moves per edge); the normal stays the outgroup; return copies.
`topology_key(tree)`: same key for the same shape, whatever the inner names or child order.
`nni_search(tree, evaluate, max_iter)`: steepest descent; take the best **strict** improvement; skip seen shapes; return `(best_tree, trace)`.
It knows nothing about the engine: you pass `evaluate`.
**Test:**

```python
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
```

## Step 38: `medicc/core.py` + `medicc2` — wire NNI in

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/core.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc2`
* **Edit in NEW:**
  * `medicc/core.py`
  * `medicc2`
* **Test:** create `tests/migration/test_38_nni_core.py`

`main(..., nni_mode=..., nni_max_iter=...)`; `evaluate` = reconstructed tree length. CLI `--nni-mode`, `--nni-max-iter`. Write `PREFIX_nni_trace.tsv`.
**Test:** on `meso5` with a bad start tree the length goes down (REF: 98 → 67). Same result with `-j 1` and `-j 2`.

## Step 39: `medicc/core.py` — FastME

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/core.py`
* **Edit in NEW:** `medicc/core.py`
* **Test:** create `tests/migration/test_39_fastme.py`

**Idea.** `infer_tree_topology(..., method='fastme')`: write a PHYLIP matrix to a temp folder, run `fastme -i D.phy -o T.nwk -m B -n -s -T 1 -z 104000`, read the tree, root on the normal like NJ does.
Long sample names break FastME (64-byte buffer): use safe temporary names and map them back.
**Test:** a sample name of 100 characters comes back unchanged.

## Step 40: `medicc/core.py` — fall back to NJ

**Files** (paths from NEW's root)

* **Read in REF:** `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/core.py`
* **Edit in NEW:** `medicc/core.py`
* **Test:** create `tests/migration/test_40_fallback.py`

`select_tree_method`: use NJ when asked (`--tree-method nj`), when FastME is not found, or with fewer than 4 samples. Log why.
**Test:** with `fastme="no-such-program"` the run finishes with NJ and logs a warning.

## Step 41: `medicc/conftest.py` + `medicc2` — FastME in tests and CLI

**Files** (paths from NEW's root)

* **Read in REF:**
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/conftest.py`
  * `../medicc-full-fst-lloh-wgd2-capped-x2/medicc2`
* **Create in NEW:** `medicc/conftest.py`
* **Edit in NEW:** `medicc2`
* **Test:** pytest collect, see below

`conftest.py` finds FastME (or `FASTME=...`) and skips only tests marked as needing it. CLI: `--tree-method {fastme,nj}`, `--fastme PATH`.
**Test:** `python -m pytest medicc --collect-only -q`.

---

# <a id="phase-8"></a>Phase 8 — Ship it

[↑ Contents](#contents)

**Theme:** lesson tests explain pieces. Now real tests check the whole thing, and others can install it.

| Step | Create / edit in NEW | Read in REF | What it checks |
|---|---|---|---|
| 42 | create `medicc/test_fstengine.py` | `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_native.py` | Your golden fixture, correlated joins, errors after `close()`, no-WGD, event replay, CLI. Turn your best lesson tests into pytest tests. |
| 43 | create `medicc/test_nni.py` | `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_nni.py` | Neighbour shapes; tree length goes down on a fixed example |
| 44 | create `medicc/test_fastme.py` | `../medicc-full-fst-lloh-wgd2-capped-x2/medicc/test_fastme.py` | Name round trips, missing FastME, explicit NJ, small samples |
| 45 | edit `.github/workflows/tests.yml` | `../medicc-full-fst-lloh-wgd2-capped-x2/.github/workflows/tests.yml` | CI builds the package and runs the old groups **plus** engine, NNI and FastME tests |
| 46 | edit `doc/medicc2.yml` | `../medicc-full-fst-lloh-wgd2-capped-x2/doc/medicc2.yml` | Add FastME. Keep Python 3.12 / OpenFST 1.8.4 |
| 47 | edit `README.md`, `CHANGELOG.md` | `../medicc-full-fst-lloh-wgd2-capped-x2/README.md`, `../medicc-full-fst-lloh-wgd2-capped-x2/CHANGELOG.md` | Native vs `--fst`, no positive pruning, total CN, NNI, FastME, build command. One CHANGELOG entry per phase |
| [48](#step-48) | summary, CLI, docs and tests | REF working-tree files listed below | Every reconstructed edge gets a WGD count that agrees with full event calling. |

Write your tests first. **Then** read REF's test files and add any case you missed.

## <a id="step-48"></a>Step 48 — Report per-branch WGD counts by default

**Problem.** Step 32 already saves the optimal WGD count for each reconstructed edge. Users who only need counts should be able to read them from a default CLI run.

**Order.** Use `medicc/core.py`, `medicc2`, `README.md`, and `medicc/test_native.py` in the REF working tree as the reference for reporting.

1. In `medicc/core.py`, use `final_tree.branch_wgd_counts` for `wgd_status` in the patient summary.
2. In `medicc2`, write `<prefix>_branch_wgds.tsv` with columns `parent`, `child`, `wgd_count` on default built-in-model runs. Include zero counts. With `--no-wgd`, each reconstructed branch gets zero. Custom-FST and topology-only runs have no inferred counts and omit the table. Document this output in `README.md`.

**Test.** Extend `medicc/test_fstengine.py` using REF's `medicc/test_native.py`. Check the score and tie rule against the fixed-count oracle for all 6,561 two-bin profile pairs. Use the fixed tree with one WGD on `internal_1 → internal_2` and two on `internal_2 → leaf8` to check edge attribution. Run the CLI with and without `--events` and compare every default count with the number of WGD event rows for that child, including branches with no such rows.

```bash
python setup.py build_ext --inplace
python -m pytest -q medicc/test_fstengine.py
```

**Final check:**

```bash
rm -f medicc/fstengine/_fstengine*.so && python setup.py build_ext --inplace
MPLBACKEND=Agg python -m pytest medicc -k 'not ipynb' --timeout=600 --durations=15
for t in tests/migration/test_*.py; do python -B "$t" || break; done
```

Then run the same examples in REF and NEW, with a fixed tree and without. Compare distances, branch lengths, tree length and event counts **as numbers**.
Ties may pick a different ancestor string; that is fine if the cost is the same and the events replay.
Last: install the package and run `import medicc` and `medicc2 --help` from **outside** the checkout (this finds missing data files).

---

## <a id="references"></a>References: how close each one is to REF

[↑ Contents](#contents)

All files are in `../medicc-full-fst-lloh-wgd2-capped-x2/reference/`. **Code in REF** = the share of the
reference's code lines that also appear in REF's production file, in order (comments, docstrings,
`#include`s and whitespace ignored; `native` read as `fstengine`). **REF has more** = REF lines not in the
reference, mostly later steps (bounds, A*, cache) or later phases (histories, message inspection, NNI).

The comparisons through Step 31 use the scalar-scoring reference from that phase. Steps 32–36 use the reference working tree with branch counts and saved-score tracing.

* **Same as REF:** the code is REF's (comments, `#include`s, names and line wrapping may differ).
* **Part of REF:** REF's code with later steps left out, plus small changes (your names, your error texts).
* **Own version:** written for the plan; REF has no such intermediate file.

| Step | Reference | Code in REF | REF has more | Verdict |
|---|---|---|---|---|
| 7 | `step07_1_search.hpp` | 94% | 28 | part of REF (no A*) |
| 8 | `step08_1_messages.hpp` | 49% | 99 | own version: simplest `join` / `resolve` |
| 9 | `step09_1_scoring.hpp` | 60% | 105 | own version: simplest `score` |
| 10 | `step10_1_fstengine.cpp` | 58% | 132 | own version: your `load_model`; REF adds histories, message inspection |
| 11 | `step11_1_model.py` | 93% | 29 | part of REF |
| 12, 13 | `step12_1_setup.py`, `step13_1_setup.py` | 38% | 78 | own version: master's `setup.py` (REF has the PGO build) |
| 14 | `step14_1_scheduler.py` | 99% | 4 | part of REF (no shortening, no `_finish_row`) |
| 14 | `step14_2_init.py` | 100% | 0 | **same as REF** |
| 15 | `step15_1_io.py` | 97% | 8 | part of REF |
| 16 | `step16_1_ancestors.py` | 100% | 0 | **same as REF** |
| 17 | `step17_1_core.py` | 92% | 113 | part of REF (events off, no NNI / FastME) |
| 18 | `step18_1_init.py` | 95% | 2 | part of REF (no `medicc.nni`) |
| 19 | `step19_1_medicc2` | 94% | 43 | part of REF (no events / NNI / FastME options) |
| 20 | `step20_1_test_fsts.py` | 100% | 0 | **same as REF** |
| 21 | `step21_1_test_medicc.py` | 99% | 14 | part of REF (no Phase 6/7 tests) |
| 22 | `step22_1_bench.py` | 22% | 99 | own version: REF's benchmark is for PGO builds |
| 23 | `step23_1_fst_operations.hpp` | 99% | 1 | **same as REF** (final) |
| 23 | `step23_2_messages.hpp` | 80% | 32 | own version: `join` chromosome by chromosome, no bounds |
| 23 | `step23_3_scoring.hpp` | 77% | 87 | own version: split, no cache / bounds |
| 24 | `step24_1_types.hpp` | 94% | 4 | part of REF |
| 24 | `step24_2_bounds.hpp` | 91% | 183 | part of REF (2 functions; `cache_score` without size limit) |
| 24 | `step24_3_scoring.hpp` | 82% | 78 | own version: cache, no bounds |
| 24 | `step24_4_fstengine.cpp` | 57% | 131 | own version (as Step 10) |
| 24 | `step24_5_model.py`, `step24_6_scheduler.py` | 94%, 98% | 25, 4 | part of REF |
| 25 | `step25_1_generate_chromosome_bound.py` | 100% | 0 | **same as REF** (output path only) |
| 25 | `step25_2_chromosome_constants.hpp` | 100% | 0 | **byte-identical to REF** |
| 26 | `step26_1_bounds.hpp` | 100% | 11 | part of REF (no cache size limit) |
| 26 | `step26_2_messages.hpp` | 91% | 0 | `join` / `resolve` **same as REF**; `make_graph` still here |
| 26 | `step26_3_scoring.hpp` | 96% | 43 | part of REF (no certify, no A*) |
| 27 | `step27_1_types.hpp` | 90% | 2 | part of REF (no `score_key_bytes`) |
| 27 | `step27_2_astar.hpp` | 96% | 2 | **same as REF** (final) |
| 27 | `step27_3_pair_filter.hpp` | 99% | 2 | REF except the 2 lines of Step 30 |
| 27 | `step27_4_search.hpp` | 98% | 3 | **same as REF** (final) |
| 27 | `step27_5_messages.hpp` | 100% | 0 | **same as REF** (final) |
| 27 | `step27_6_scoring.hpp` | 96% | 37 | part of REF (no greedy / certify) |
| 27 | `step27_7_fstengine.cpp` | 51% | 131 | own version (as Step 10) |
| 28 | `step28_1_shortening.py` | 100% | 0 | **same as REF** |
| 28 | `step28_3_scheduler.py` | 99% | 1 | REF except `clear()` instead of `_finish_row()` |
| 29 | `step29_1_scoring.hpp` | 99% | 2 | scalar scoring before the Step 32 count |
| 30 | `step30_1_pair_filter.hpp` | 100% | 0 | **same as REF** (final) |
| 31 | `step31_1_types.hpp` | 91% | 1 | part of REF (no `loss` / `gain` / `doubling`, Phase 6) |
| 31 | `step31_2_bounds.hpp` | 100% | 0 | bounded cache before the Step 32 count |
| 31 | `step31_3_fstengine.cpp` | 49% | 131 | own version (as Step 10; REF adds histories, message inspection) |
| 31 | `step31_4_model.py` | 94% | 21 | part of REF (no `history`, no `am_*`) |
| 31 | `step31_5_scheduler.py` | 100% | 0 | **same as REF** (final) |
| 32 | `step32_1_bounds.hpp` | 89% | 21 | track the count of the best feasible upper bound |
| 32 | `step32_2_scoring.hpp` | 89% | 14 | retain the smallest optimal WGD count |
| 32 | `step32_3_fstengine.cpp` | 52% | 142 | Phase 5 loader with directed branch scoring |
| 32 | `step32_4_model.py` | 93% | 30 | Python branch-score API |
| 32 | `step32_5_core.py` | 91% | 125 | count WGDs on the resolved tree |
| 33 | `step33_1_types.hpp` | 87% | 1 | add history primitives |
| 33 | `step33_2_history.hpp` | 100% | 0 | record bin histories in output labels |
| 33 | `step33_3_fstengine.cpp` | 55% | 120 | expose both history entry points |
| 34 | `step34_1_model.py` | 94% | 10 | Python history API |
| 35 | `step35_1_event_reconstruction.py` | 99% | 1 | turn stages into event rows |
| 35 | `step35_2_core.py` | 94% | 123 | enable events and pass the saved counts |
| 35 | `step35_3_medicc2` | 94% | 49 | enable the events flag |
| 35 | `step35_4_test_medicc.py` | 100% | 12 | event expectations for the NJ pipeline |
| 36 | `step36_1_bootstrap.py` | 96% | 12 | model settings in bootstrap runs |
| 36 | `step36_2_medicc2` | 95% | 45 | bootstrap settings for the NJ pipeline |

The Step 31 benchmark compared scalar scores and timings on meso5 and all 10 gundem patients. Step 32 adds branch counts, and Step 33 adds history tracing.

---

## <a id="appendix"></a>Appendix: what we keep and what we never build

**Keep:** `fstlib` submodule (rev `8216876`) and symlink, `nj.py`, `stats.py`, `factory.py` (with Step 1), master's `objects/*.fst` and `*.bed`,
`tools/medicc-*.py`, examples, notebooks, `tests/oracle.py`, `tests/migration/`.

**Never build** (from older plans or experiments; not needed):
`medicc/full_fst`, separate `direct_pair/`/`ancestors/` engines, Boost.Graph, `scripts/build.py`, `FULL_TWO`, upper/lower FST pairs,
`tree_hash.py`, the quotient A* heuristic (`quotient`, `child_lattice`, `Pattern`; removed in `a0ff789`), SPR, simulated annealing, plateau/frontier NNI, `--search`/`--diagnostics`/`NF_*` switches, stats counters, `medicc2-legacy`.
REF's `medicc/cext/full_fst/.../build/*.so` files are old build leftovers.
