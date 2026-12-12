# Version 1

## Unreleased

* New built-in model `medicc.fstengine`: a C++ OpenFST engine (built by `setup.py`) with losses including LOH and
  gains around up to two whole-genome doublings per branch, copy numbers capped at 8 and no pruning. Every event
  costs 1 and each WGD doubles the whole genome. Allele-specific and total copy numbers use the same model;
  `--no-wgd` removes the WGDs. `medicc.io.read_fst()` returns its `ModelConfig`; `--fst PATH` still loads a custom
  FST with fstlib (the 1.x FSTs stay in `medicc/objects`). `--prune-weight` > 0 needs `--fst`; `--wgd-x2` has no
  effect
* Expert option `--no-cap-wgd` (`ModelConfig(capped_wgd=False)`, `read_fst(capped_wgd=False)`).
  The default keeps the capped doubling c -> min(2c, 8). `--no-cap-wgd` only doubles copy numbers
  0..4 (to 0, 2, 4, 6, 8); a WGD is impossible while any copy number is 5..8. The uncapped A o D is stored as the
  `AD_UNCAPPED` block of `objects/ancestral_parts.txt`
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

