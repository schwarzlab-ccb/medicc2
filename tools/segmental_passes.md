# x2 gains (two-pass segmental doubling model)

`--x2-gain` is an expert option. On top of the usual +1 gain it adds an alternative x2 gain:
the same interval event (a run of segments on one chromosome, cost one) that doubles every copy
number inside instead of adding one. Enable it with `--x2-gain` or
`Model(ModelConfig(x2_gain=True))` from `medicc.fstengine`. Keep the flag off for the stock model. Rebuild the engine
(or reinstall the package) after checking out this code. A new loader accepts the extra option. The original C entry point remains available.

## What one pass means

- A applies LOH-aware losses followed by unit gains.
- S chooses any number of disjoint runs on each allele of each chromosome. Each run
  costs one, doubles each positive copy number up to 8, and can bridge zeros.
  The separator X ends a run. S can also do nothing.
- B runs A S A S A. The empty choices include A and A S A. A bin can participate
  in two local doublings per B. A chromosome can contain many more events.
- The branch chooses B, B D B or B D B D B. D doubles the whole genome, costs
  one per occurrence and resets the two local passes. All chromosomes and both
  alleles must use the same WGD count. Ties prefer fewer WGDs.
- With `--no-cap-wgd`, S and D both disallow doubling values above 4.
  With `--no-wgd`, only D is disabled. Local doublings are exported as `gain_x2`.

This is a bounded model. Three passes can improve even a diploid start.
For 1111 → 7368 the two-pass no-WGD optimum is six. With three passes the
history 1111 → 2222 → 4444 → 8444 → 7334 → 7368 costs five. The loss of
one copy across the first three bins occurs between the second and third
doubling passes. Other examples have many more than two disjoint runs within a pass.

## Implementation and checks

The OpenFST source in compose.h expands a matched pair on demand in ComposeFst.
A full materialization of repeated compositions can still visit a large product.
The general weighted determinizer in determinize.h does not guarantee termination
for a non-determinizable input. SingleShortestPath in shortest-path.h needs
competing states to remain reachable. Here we retain the actual primitive
arcs and evaluate the product at the observed bins. The OpenFST reference tests
instead compose the finite observed languages one stage at a time.

An open interval contributes one count in its stage. Replacing the cost of each
new opening by the absolute change in count, then closing at the chromosome
end, charges every event twice. Each state stores unary counts, so the distance
between states is a population count. A cheaper state can replace a more costly
one if the saving pays for every count difference. Zero bins can carry open
events until the next nonzero bin. The no-WGD solver also merges partial paths
with the same intermediate copy number. History recovery traces the primitive
choices. Run `pytest medicc/test_fstengine.py` with the built library and fstlib.

### Exact pairwise distances

The distance matrix only needs the cost of the best common ancestor. For
each chromosome and fixed pair of WGD counts, `medicc/fstengine/src/pass_pair.hpp` computes
a lower bound on that cost. It keeps the parent CN and the total open
interval count on each arm. The last count bucket includes every depth
of six or more. At each boundary the bound may choose a new assignment of
those counts to stages. Every real history is still represented, so this
relaxation can only decrease the minimum. The depth buckets never limit
the actual histories searched.

The search tests integer budgets in increasing order. Small forward and
reverse beams can establish feasibility by finding a concrete path. When
they fail, the engine searches without a beam limit before moving to the
next budget. The two sides can meet within a chromosome because an
interval spanning the cut pays only for the difference in active counts.
A zero bin can carry an unchanged count across the cut. For very short
chromosomes and small budgets the original message search is cheaper.

The ancestral up-pass still retains tied parents. Its additional pruning
accounts for the chromosome end and for the cost of open intervals. If
one child's CN changes while the other stays constant and positive, a
transition without any interval boundary requires saturation on the
constant arm. After reaching eight, at least `8 - CN` losses must be
active on that arm, plus a doubling event if it has no WGD. Below this
budget at least one boundary is required.

The normal API seeks exact answers and has no deadline. Full traceback and
tree reconstruction on fragmented inputs can take much longer than the
fixed-parent benchmark. No full-size tree runtime is implied by that benchmark.

## Timed diploid benchmark

The standalone scorer reads one capped chromosome word per line, with no X.
It emits that word and three (lower, upper) pairs for zero, one and two WGDs,
excluding the genome-wide charge. It specializes to a source of all ones.
The worker uses a short-window interval graph to bound the number of unprocessed
endpoints, dropping local ordering constraints in the graph. The selected
windows partition endpoints and can share bins. A limited search supplies
feasible histories. Exhaustive searches raise the lower bound only on a proof
of infeasibility inside a budget. A work stop preserves the current interval.
A separate stage sweep finishes unresolved zero-WGD scores exactly.

From the project directory containing this checkout and the PCAWG analysis,
with the existing local max-CN-8 environment, run

```sh
envdir="$PWD/.conda-envs/medicc2.5-maxcn-8"
repo="$PWD/feature-x2-passes"   # path of the checkout that has --x2-gain
ulimit -v 11000000
mkdir -p "$repo/build"
g++ -std=c++17 -O3 -march=native -shared -fPIC -I"$envdir/include" \
    "$repo/medicc/fstengine/src/fstengine.cpp" -L"$envdir/lib" -Wl,-rpath,"$envdir/lib" \
    -lfst -o "$repo/medicc/fstengine/_fstengine.so"
g++ -std=c++17 -O3 -march=native -fopenmp -I"$envdir/include" \
    "$repo/tools/score_passes.cpp" -L"$envdir/lib" -Wl,-rpath,"$envdir/lib" \
    -lfst -o "$repo/build/score_passes"
python3 PCAWG_WGD_analysis/scripts/18_score_passes.py "$repo/build/score_passes"
PYTHONPATH="$repo" "$envdir/bin/python" PCAWG_WGD_analysis/scripts/19_validate_passes.py \
    --binary "$repo/build/score_passes"
```

The driver compresses adjacent identical columns, reuses duplicate chromosomes,
adds the WGD cost once per sample and count, and refines only inconclusive binary
calls. With L and U denoting genome lower and upper scores, no WGD is proved
when U0 ≤ min(L1,L2). WGD is proved when min(U1,U2) < L0. A blank event total
means the minimum is still bounded. A blank WGD count means the exact
multiplicity is unproved. Labels are joined after inference. The time limit
is a hard stop, so a failed run does not replace the results with guesses.

The first pass uses one million work units per chromosome and WGD count.
The second uses 50 million for remaining candidates. A final step revisits
only the one-WGD branch where it can change an unresolved call. Both
directions get a budget of 200 million. These units control search effort,
not seconds. Use `--refine 0 --final-work 0` for the first pass only.
The optional `--refine-one` scorer mode expects a chromosome followed by
its six previously certified bounds. It requires valid prior bounds.

The validation script enumerates ordinary interval edits and all binary
masks for a single S. It counts runs in each mask and uses whole-profile
shortest paths. The optional binary check compares the reported bounds
with these reference distances for all WGD counts, and separately forces
the last refinement step with loose initial bounds.

For the local cohort, `20_audit_passes.py` independently reconstructs all
labels, counts and totals by testing the corners of each sample's cost
intervals. `21_refine_passes.py` accepts the same binary as script 18 and
runs an optional larger search only on unresolved one-WGD comparisons.
It limits each word to 47 seconds by default and stores any completed
refinements separately in `passes_extra_chromosomes.tsv` and
`pcawg_passes_extra.tsv`. The timing from script 18 excludes this extra run.
Use a fresh checkpoint if the model, profiles or original bounds change.
