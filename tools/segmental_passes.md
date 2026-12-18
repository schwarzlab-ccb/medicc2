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

The distance matrix only needs the cost of the best common ancestor.
For a pair of genomes, the solver keeps a separate lower bound and
chromosome position for each choice of WGD counts on the two arms.
It refines the smallest bound by scoring the next unknown chromosome,
then reconsiders which choice is cheapest. This can avoid an expensive
last chromosome on a WGD choice that has already fallen behind. Each
refinement replaces a lower bound with an exact cost or proves that
the choice cannot improve the best feasible score. The minimum is
certified when a lowest bound is exact or all bounds meet the feasible
score. The WGD counts still apply to the entire genome. Directed branch
scores, history reconstruction and tied ancestors retain their original
selection rules.

For each chromosome and fixed pair of WGD counts, `medicc/fstengine/src/pass_pair.hpp` computes
a lower bound on that cost. It keeps the parent CN and the total open
interval count on each arm. The small table groups depths of six or more.
For pairs with at least twelve compressed bins and a budget of at least
seven, the wider table groups depths of ten or more and also records
whether any D or S reached copy number eight. An earlier doubling can
flatten a segment even if later losses bring it below eight before a WGD.
At each boundary the bound may choose a new assignment of
those counts to stages. Every real history is still represented, so this
relaxation can only decrease the minimum. The depth buckets never limit
the actual histories searched.

When the first short searches with a WGD and the wider table fail at
a budget of at least nine events, the solver can retry that budget
with a more detailed bound. A small surviving set can otherwise hide
millions of candidate transitions. It tracks the number of open losses
in the final B, counting four or more together. Total depth is grouped
from eight upwards. The table uses about 152 MiB per cap mode, shared
by threads and initialized on demand. To bound temporary storage, this
restart is used only for chromosomes with at most 128 compressed bins.
The usual exact search continues on longer chromosomes.

The search tests integer budgets in increasing order. Small forward and
reverse beams can establish feasibility by finding a concrete path. Extra
attempts use just the final unit edits of each B, with or without the S
passes. For a fixed parent the solver also tries the lower bound directly
to avoid keeping paths that cannot afford to close the chromosome. When
they fail, the engine searches without a beam limit before moving to the
next budget. The two sides can meet within a chromosome because an
interval spanning the cut pays only for the difference in active counts.
A zero bin can carry an unchanged count across the cut. For very short
chromosomes and small budgets the original message search is cheaper.

The two frontiers can also rule out a candidate before they meet.
By the triangle inequality, the cost of the unprocessed gap is at
least the Hamming distance between its endpoint keys. If no opposite
key can be reached within the remaining budget, the candidate cannot
be part of a solution. The same calculation detects a cheaper state
that dominates a candidate in its own layer.

For a candidate q, stored key v and remaining boundary budget R, the
test is `cost(v) + |v xor q| <= R`. Group stored keys by their number
of openings `o = (cost(v) + |v|) / 2`. Within a group the test reduces
to `|v & q| >= o + ceil((|q| - R) / 2)`. A bit matrix evaluates this
threshold for 64 keys at a time. For fewer than 96 stored keys or
more than 15 active intervals in q the implementation uses a direct
scan. Both paths evaluate the same inequality.

### Reductions specific to scalar distances with a free ancestor

These rules preserve the minimum for each fixed pair of WGD counts.
They may change which parent realizes it, so they apply only to K. For a
vector of counts along a chromosome, let TV be the sum of absolute changes
with a zero at each end. This is twice the event cost. On zero runs, a
carried gain or doubling can change at the next positive bin. A loss
that reduces a bin to zero can carry excess depth until needed again.
Moving a change through such a run to the next informative bin or the
chromosome end never increases TV.

* If both observations are zero, deleting the column cannot increase TV.
  Reinsert it with parent zero and carry the counts on both arms to see
  the reverse inequality. Separators always remain.
* If an arm is positive throughout, all its intermediate CNs are positive.
  Within any A, replace the loss and gain counts by the negative and
  positive parts of their signed difference. The output is unchanged and
  total TV cannot increase.
* If both arms are positive, let u and v be their CNs after the first A.
  Choose the pointwise maximum of u and v as the parent. The initial
  losses are the two parts of u − v, with no initial gains. Their total
  TV is TV(u − v), at most that of the original four count vectors.
* If only the left arm is positive, let p be its initial gains minus
  losses and z the old parent. Choose z + p as the new parent, so the
  left first A is empty. With right initial counts l and g, put t = l + p.
  Use the positive part of t as the new loss count, clipped to eight,
  and add the negative part to g. For t ≥ 0 this preserves the post-loss
  CN including zero. For t < 0 the original post-loss CN exceeds z + p,
  so the extra gains restore the same positive output. Clipping is
  nonexpansive and the two parts of t have total TV equal to TV(t).
  The right-hand version follows by symmetry.
* If neither arm is positive throughout, subtract the pointwise minimum
  of the two first loss counts from both and lower the parent by that
  amount. No shared-zero bins remain, so at least one post-loss CN is
  positive. The resulting initial losses have total TV equal to the TV
  of their difference. Any necessary surplus on an LOH run can be carried
  only where the other arm has zero initial loss.

### Preserving tied ancestors

The ancestral up-pass still retains tied parents. Its additional pruning
accounts for the chromosome end and for the cost of open intervals. If
one child's CN changes while the other stays constant and positive, a
transition without any interval boundary requires saturation on the
constant arm. After reaching eight, at least `8 - CN` losses must be
active on that arm, plus a doubling event if it has no WGD. Below this
budget at least one boundary is required.

The message bound retains the child acceptor states and projects the
active vectors to their depths. It can skip repeated observations in
this lower bound by the triangle inequality. The full search reuses a
layer only when the child transitions, projected bounds, ordered active
keys and costs are unchanged. Traceback visits each original bin. In
particular, the parent can still change inside identical child runs.
Excessively wide acceptors bypass the optional bound and use the exact
search directly.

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
