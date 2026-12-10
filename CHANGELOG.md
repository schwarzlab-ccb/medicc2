# Version 1

## Unreleased

* New built-in model `medicc.fstengine`: a C++ OpenFST engine (built by `setup.py`) with losses including LOH and
  gains around up to two whole-genome doublings per branch, copy numbers capped at 8 and no pruning. Every event
  costs 1 and each WGD doubles the whole genome. Allele-specific and total copy numbers use the same model;
  `--no-wgd` removes the WGDs. `medicc.io.read_fst()` returns its `ModelConfig`; `--fst PATH` still loads a custom
  FST with fstlib (the 1.x FSTs stay in `medicc/objects`). `--prune-weight` > 0 needs `--fst`; `--wgd-x2` has no
  effect
* Maximum copy number 16 (was 8) for the built-in model: `--maxcn` defaults to and allows up to 16, and the
  WGD is uncapped: c -> 2c for copy numbers 0..8 only (to 0, 2, ..., 16); a WGD is impossible while any copy
  number is above 8 (the capped doubling min(2c, 16) is not built: its A o D does not determinize in reasonable
  time at 16). `--no-cap-wgd` is accepted and has no effect. Profile strings use one symbol per copy number, 0-9 then a-g (hex extended by
  g = 16; `medicc.tools.CN_SYMBOLS`); data frames and output files keep decimal copy numbers. `factory.create_loh_fst` and `L_LOH` follow the symbol table (they were fixed
  to 0..8), and `factory.create_power_fst` builds `L`/`L_LOH` by squaring (the step-by-step composition takes hours at 16)
* New exact search for scores, join and resolve (`fstengine/src/chain_search.hpp`), needed for copy numbers up to 16:
  the WGD layers are no longer composed with OpenFST. The search tracks the genomes after each WGD itself and prunes
  with the boundary relaxation along the path into each state (one-branch tables `END1`/`EDGE1` in
  `chromosome_constants.hpp`), under a cost limit that is raised step by step. The delayed OpenFST graph stays as
  the reference (`tests/migration/test_27_astar.cpp`). Among equally good ancestors a different one can be chosen,
  so branch lengths can move between branches while the tree length stays the same
* The maximum copy number of the built-in model is selectable: `--maxcn 16` (default) or `--maxcn 8`
  (`ModelConfig.max_cn`, `medicc.io.read_fst(max_cn=...)`); other values are rejected. The input is capped at it,
  ancestors stay within it and a WGD doubles copy numbers up to `maxcn` / 2, so 8 and 16 are different models (8 only
  removes histories: its scores are never below those of 16). The engine's alphabet is a compile-time constant
  (`MAX_CN` in `fstengine/src/types.hpp`), so `setup.py` builds the engine twice, `_fstengine8` and `_fstengine16`
  (`fstengine/src/fstengine8.cpp`, `fstengine16.cpp`), each with its own model file (`objects/ancestral_parts_8.txt`,
  `objects/ancestral_parts.txt`; `tools/export_model_parts.py --max-cn`) and bound tables
  (`fstengine/src/chromosome_constants_8.hpp`, `_16.hpp`; `tools/generate_chromosome_bound.py --max-cn`)
* Per-branch WGD counts by default: `_branch_wgds.tsv` (`parent`, `child`, `wgd_count`, including zero counts) and
  `final_tree.branch_wgd_counts`. Ties between histories with different numbers of WGDs use the fewest WGDs. The
  `wgd_status` of `_summary.tsv` no longer needs `--events`
* Event reconstruction (`--events`) traces minimum-cost histories of the built-in model and splits them into unit
  interval events in their order on the branch (`event_order`). The events replay every branch and their number
  equals the branch length. `--events` with `--fst` is rejected. Removed the FST-based event calling and WGD
  detection (`calculate_cn_events_per_branch`, `io.load_main_fsts`, `core.detect_wgd`)
* Tree plots mark branches with WGDs ("WGD", "2×WGD"); `--plot-wgd false` draws them as before
* Tree topologies are inferred with FastME (balanced minimum evolution with NNI and SPR, fixed seed) by default.
  New options `--tree-method {fastme,nj}` and `--fastme PATH`. If FastME is not found or there are fewer than 4
  samples, MEDICC2 logs a warning and uses neighbour joining. FastME is added to `doc/medicc2.yml`
* Optional NNI topology refinement (`--nni-mode`, `--nni-max-iter`), scored by the total tree length after ancestor
  reconstruction. Writes `_nni_trace.tsv`
* Bootstrap runs use the model and tree method of the main run and need at least 5 resamples
* Bugfixes
    * `_events_overlap.tsv` lists every WGD event (previously only the last one was kept)
    * `wgd_status` separates several branches with " and "
* Notebooks updated for the built-in model
* Tech stack update: Python 3.12, numpy 2, pandas 3, Cython 3 and OpenFST 1.8.4

## Version 1.1.2

* Exchange `@cache` for `@lru_cache(maxsize=None)`

## Version 1.1.1

* Hotfix: Added extra compilation arguments to fix installation bugs

## Version 1.1.0

* Faster pairwise MED distance calculation 

## Version 1.0.4

* added legacy_loh_asymm_fst
* Bugfixes
    * plot_cn_heatmap in case max cn is 1
    * Bugfix for inputs with a single chromosome in _read_tsv_as_dataframe
* Misc
    * Additional checks for import_tree
    * Some changes to prevent pandas warnings

## Version 1.0.3

* Added CHANGELOG
* Notebooks
    * Bugfix in phasing_demo
    * Added "Detecting multiple WGDs" to WGD_detection notebook
* Added --no-plot-tree flag
* Misc. warnings and f-string formats

