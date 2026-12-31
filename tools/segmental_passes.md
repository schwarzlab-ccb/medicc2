# x2 gains (two-pass segmental doubling model)

`--x2-gain` is an expert option. On top of the usual +1 gain it adds an alternative x2 gain:
the same interval event (a run of segments on one chromosome, cost one) that doubles every copy
number inside instead of adding one. Enable it with `--x2-gain` or
`Model(ModelConfig(x2_gain=True))` from `medicc.fstengine`. Keep the flag off for the stock model. Rebuild the engine
(or reinstall the package) after checking out this code. A new loader accepts the extra option. The original C entry point remains available.

## Shared search for the default model

With the flag off, each block is exactly **A**. The only active stages in
the interval search are L and G. D still occurs between successive blocks,
so the branch choices are A, A D A and A D A D A. Keeping only the two
unit stages is important. Disabling the S operations alone would leave
extra passes through L and G.

The matrix uses merged run boundaries for both modes. Common zero bins
can be omitted in a scalar pair score by restoring the free parent at zero
and carrying open intervals through that bin. Ancestral joins still keep
every column and all tied parents. The ordinary top-down pass keeps the
OpenFST choice between equally good child profiles. Directed event
histories also retain their original implementation.

The ordinary projection stores inactive stages as identities. Its cache
is separate from the segmental cache and distinguishes capped and
uncapped WGD. In the decision diagram the last L,G of each block form
the complete ordinary search, with no witness-only work limit. Older
model files lacking the segmental primitive retain the OpenFST fallback.
Rebuild the native library together with the Python scheduler before
using this implementation.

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

For compressed chromosome pairs of at most 64 bins per arm, each worker
caches all nine pairs of lower and upper bounds together. Two equal-length
strings in arm order form the key. An exact refinement sets both bounds
to the same value. A search that runs out of budget leaves the bounds
unchanged unless it rules out every cost below an existing feasible
upper bound. A worker clears this cache at 32,768 entries or when the
caller clears the model. The same chromosome pair can therefore recur in
different genomes without fixing either genome's WGD choice.

With local doubling enabled, `matrix.hpp` validates the layout once
per sample and records the end of each run of equal copy numbers. Each
X gets its own run, including consecutive separators. The scheduler
passes a row or a strided part of a row to the engine in one call.
Merging two run lists visits the union of their change positions, the
same columns as shortening the two profiles together. Only the scalar
distance uses this representation. Ancestral reconstruction keeps the
original profiles and all possible breakpoints.

Workers on a single matrix can also reuse completed chromosome scores
across rows. For a fixed model, the two strings and the two WGD counts
determine this cost. The shared cache covers pieces of 3 to 64 bins
searched with room for at least three edits and clears at 65,536 keys.
Only lookup and insertion take the lock. A failed search within a
budget is never shared. The cache is released after the workers finish.

For multi-threaded matrices with local doubling enabled, the scheduler
starts rows with the most changes on a single chromosome first. It splits
the first few long rows into interleaved sets of columns so neighbouring
comparisons can run on separate workers. Other rows stay together for
cache reuse. Each upper-triangular pair is evaluated once and written
to both positions in the original sample order.

For each chromosome and fixed pair of WGD counts, `medicc/fstengine/src/pass_pair.hpp` computes
a lower bound on that cost. It keeps the parent CN and the total open
interval count on each arm. The small table groups depths of six or more.
For pairs with more than 128 compressed bins and an upper bound of at
least seven, the solver starts with a wider table. On shorter pairs it
switches to that table when the first unproven budget reaches seven.
The table groups depths of ten or more and also records whether any
D or S reached copy number eight. An earlier doubling can
flatten a segment even if later losses bring it below eight before a WGD.
At each boundary the bound may choose a new assignment of
those counts to stages. Every real history is still represented, so this
relaxation can only decrease the minimum. The depth buckets never limit
the actual histories searched.

If the short searches fail, the solver can retry with a more detailed
bound at eleven events. It counts open losses
in the final B, grouping four or more together, and groups total depth
from eight upwards. The table uses about 152 MiB per cap mode, shared
by threads and initialized on demand. Only chromosomes with at most
128 compressed bins use this table. The other chromosomes keep their
original exact search. For dense labels the implementation first minimizes
over the next right-arm label at fixed parent and left-arm label. It then
minimizes over the remaining labels. This changes the evaluation order
of the same minimum. A table built for a small budget is replaced before
the search exceeds that budget.

When building any of the three depth tables, the engine precomputes where
each label can move at each primitive. The two bins move independently
until the transition charges the absolute difference in their counts.
The first loss after a WGD has a separate row because the WGD changes
its input and resets the final-block loss count. A transition applies
to all 45 unordered parent CN pairs. The engine updates their costs
together, using one byte per pair. Even 24 stages of eight boundaries
each fit below the unreachable value of 247. For each stage the temporary
matrix contains only reachable labels. The exported table retains its
full indexing and uses 255 for unreachable entries.

For these hard scalar pairs up to 30 local events, `pass_diagram.hpp`
stores the cost for every surviving vector of open counts in a weighted
decision diagram. A path reads the left arm backwards from its observation
to possible parent copy numbers and then the right arm forwards to its
observation. Each level chooses one count. Subtracting the minimum outgoing
cost and adding it to the incoming link lets nodes with identical remaining
costs share storage. At a new bin the solver adds the absolute change from
each prior count and keeps the pointwise minimum. The initial counts are
zero and the last bin also pays for closing each interval.

At the last bin a scalar query only needs to decide whether any path
fits its budget. Changing a count from q to d and closing it costs
`|d − q| + d = q + 2 max(0, d − q)`. For d ≤ q, all reachable
copy numbers can therefore share one mask at the same cost. The search
stops on its first witness and caches only failed queries. Each worker
reuses small allocations between pairs, resetting the layers and the
terminal sentinel before each search. A separate reverse
diagram provides bounds during ancestor reconstruction. The forward
search retains the tied profiles and histories.

Two reductions keep this search exact.

- At zero, a primitive can carry its previous count. For a loss that
  reaches zero from a positive input the relaxed depths form an interval
  from that input to eight. Clamping the previous depth to the allowed
  interval gives the original carry rule. It cannot increase the total
  variation because any excess change can be deferred to the next cut.
- While choosing the new counts, a second copy-number mask tracks paths
  that move strictly fewer boundaries from the previous counts. If one
  reaches the same output, the omitted changes can be deferred at no extra
  cost by the triangle inequality. Among minimum-cost histories choose
  one with the smallest sequence of boundary costs in lexicographic
  order. Such a history never needs a discarded move. The suffix test
  minimizes over a superset of possible parents and saturation flags.

The scalar solver can try shorter histories at the current budget.
Fixing a prefix of each ASASA block to zero open intervals leaves its
last A or ASA. The S in ASA is still optional, so the trial can share the
same two-state primitive as the full search. The trials overlap. They
do not enumerate the Cartesian product of pass counts across blocks.

For scalar pairs with up to 128 distinct runs the solver takes these steps.

- From four through ten events it first tries A on both arms. From
  seven through ten it can also try ASA on both arms. Failure leads
  directly to the full decision diagram using the current projection.
- From eleven through thirty events it can switch to the loss projection.
  The asymmetric trials use ASA on one arm and A on the other, in both
  assignments, before trying ASA on both. All three restrict the final
  block too. Short trials limit intermediate cost to within five of
  the cheapest prefix and stop above 12,000 nodes in a layer.
- With a WGD and at least twelve events another trial allows a full
  final block with A before each WGD. At fourteen events this can be
  extended to ASA before each WGD.
- A stage fixed at zero has only one arc. It has no WGD, leaves the
  label unchanged and adds zero cost, so it can reuse its child's
  node identifier. At other stages a prior count q with residual
  budget r only needs to consider counts in [q − r, q + r]. Every
  other transition costs more than r even before any closing cost.

Longer chromosomes and larger budgets retain the unrestricted frontier
search. In a distance matrix, before refining a WGD choice on a chromosome
with at least five runs, a cheaper projection can first strengthen the
remaining chromosome bounds. This projection merges open counts of two
or more. It can postpone a WGD choice until it becomes competitive again.

Any path found certifies feasibility. If the trials fail, the full
search still runs before the solver can reject the budget.
The size and budget thresholds above select the algorithm. They impose
no event limit on the answer.

During ancestral reconstruction several chromosomes can stay linked
by the child's tied profiles. At each X the bound follows both child
arcs and carries the minimum remaining cost for their destination states.
It resets the interval counts at X. This retains the dependence between
chromosomes when estimating the cost, while the actual search continues
to track both child states. From six events upwards, a difficult join
can include the saturation flag in this estimate. If the frontier grows
beyond 4,096 entries, the solver can also track the number of open losses
in the last block. The saturation projection allows 4,096 distinct
suffix tables with segmental gains and 512 otherwise. The 4,096 tables
use at most 69 MiB for their cost arrays. The more detailed loss
projection allows 256 tables. These bounds only filter future
transitions and leave the stored
traceback intact. For either marked projection with at least 96 possible
suffixes, the solver updates a row of right-arm depths together. The
absolute boundary cost is symmetric, so swapping both endpoints puts
the desired costs next to each other in memory. A large product of
child states can skip an optional bound without dropping a path.

For a segmental join of two fixed words with at most one WGD across
both arms, `pass_suffix.hpp` builds a reverse diagram for budgets from
6 to 25 local events on at most 128 runs. The arm with a WGD carries
an extra B block. The query reads the left arm's blocks and stages in
reverse order and the right arm's in forward order, with the doubling
between blocks. It retains initial losses on both arms because a
fixed prefix can carry either loss into the suffix. At each cut it
bounds the remaining cost by minimizing the suffix cost plus the
absolute change from the prefix counts. Repeated observations can be
omitted in this bound by the triangle inequality. They stay in the
forward search so an optimal parent can still change at any position.
Only the forward search records tied parent words. Once the index passes
three million nodes, the remaining cuts use the regular forward search.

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

The initial bound relaxes each child to the set of possible copy numbers
at each position. The shortest path through these sets needs only two
adjacent layers of at most 81 copy-number pairs. At each chromosome end
the solver adds the final boundary and rounds half the distance up before
resetting the layer. The full search still follows both child acceptors.

For the upper bound, any complete path through each trimmed child
acceptor gives a feasible pair of profiles. All paths share the same
subtree cost. The bound uses a constant or pointwise ancestor, so
repeating identical aligned columns simply extends the same events.
Only these example profiles are shortened. The exact search keeps the
original columns, including potential breakpoints inside a constant run.

For segmental gains, when both children have a single possible word,
the scalar pair solver can give the exact genome-wide optimum before
traceback. Below an initial upper bound of six events we skip this extra
work. Otherwise we compute the genome-wide score only if the initial
bounds disagree. For each remaining WGD count pair we refine uncertain
chromosome costs, starting with short pieces. Even if the lower bounds
already sum to the optimum, one underestimate can hide a losing WGD
choice. We rule it out as soon as the sum exceeds the optimum. All WGD
choices that can tie still undergo traceback on the original child
messages. Only scalar scoring drops shared zeros or combines repeated bins.

With zero WGDs, a zero-cost path copies its input. If one child has just
one possible word for a piece and the other accepts it, that word is the
unique zero-cost parent. Segmental traceback emits one label per layer,
so deterministic results can skip determinization. A deterministic,
trimmed result with one state per layer is already minimal.

For a fixed parent label and fixed child arcs, if an arm can carry all
counts unchanged, changes on that arm can be deferred to the next bin.
The triangle inequality bounds the new boundary cost by the old one.
For a child that stays positive on all its paths, cancelling simultaneous
losses and gains within each A also preserves both labels. The total
variation of their signed difference cannot exceed the sum of their
individual variations. These two reductions keep every optimal parent
word. They do not use the free-parent reduction that changes the initial
copy number in a scalar pair search.

Only the two adjacent frontiers need full interval vectors. Earlier
layers store labelled predecessor lists in contiguous arrays. For a
segmental join with at least 50,000 entries counted across positions,
`pass_trace.hpp` marks the states reaching an optimal final, then
reads the surviving arcs in forward order. Each set of states reached
by the same prefix has one transition per possible next label. Since
every arc consumes a bin, the previous sets can be discarded after
each step. Repeated layers share the arc list but retain separate
reachability flags and transitions at each original bin. If a layer
exceeds 65,536 subsets or two million state memberships, the solver
uses the original backward merging procedure on the same recorded
arcs. Neither threshold removes any optimal paths.

In the down-pass the parent is fixed. For each genome-wide WGD count,
there is just one possible child word in the absence of local edits.
Follow this doubled parent through the actual child acceptor, respecting
the cap setting. A match needs no further search for this piece. Cut
only at a chromosome boundary with a single child state so that tied
choices on linked chromosomes stay together. Build separate acceptors
on demand for pieces requiring local edits. All WGD counts still
compete across the full genome.

A fixed parent with zero copies cannot reach a positive copy number.
If the example gives no finite upper bound, follow all child paths
consistent with the parent's zeros. The minimum sum of single-bin unit
edits gives a feasible upper bound without WGDs. If no path survives,
the child is unreachable even with doublings.

Each minimized, fixed-length piece has one accepting state with no
outgoing arcs. Joining that state to the next start preserves all choices
in both pieces. States at different depths accept suffixes of different
lengths, so concatenation needs no further minimization. A union of tied
genome-wide WGD choices still goes through determinization and minimization.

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

## Decision diagram regression checks

The per-level operation caches grow to 262,144 slots and then use direct
mapping. A collision can force recomputation. A miss must terminate even
when all slots are occupied. The same test compares diagram feasibility
with the unrestricted frontier at fixed WGD counts and checks dense
suffix rows against scalar minima, with and without capping. A separate
traceback check covers tied prefixes, dead branches and repeated layers.
With OpenFST in the active conda environment,
run the following from the repository root.

```sh
mkdir -p build
g++ -std=c++17 -O2 -I"$CONDA_PREFIX/include" tools/check_pair_diagram.cpp \
    -L"$CONDA_PREFIX/lib" -Wl,-rpath,"$CONDA_PREFIX/lib" -lfst -o build/check_pair_diagram
timeout 120 build/check_pair_diagram
```
