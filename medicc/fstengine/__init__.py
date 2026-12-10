
"""fstengine: the OpenFST copy-number engine (C++ in src/, ctypes wrapper in model.py).

P = A + ADA + ADADA with A = L_LOH o G (losses, including LOH, followed by gains)
and the uncapped whole-genome doubling D(c) = 2c for c <= max_cn / 2 (no WGD above that). Every event
costs 1, copy numbers are capped at max_cn (one symbol each: 0-9, a-g) and ancestors are reconstructed
without pruning. Allele-specific and total copy-number data use the same model. max_cn is 16
(default) or 8 (ModelConfig.max_cn): the engine is compiled once for each.
"""
from medicc.fstengine.model import Model, ModelConfig
from medicc.fstengine.scheduler import pairwise_distances, reconstruct