"""Observed variance for scaling smartpca on the pseudo-haploid reference."""
import sys
import numpy as np
import ho_lib
from pcalib import dcenter, pairwise_inputs

ho_lib.R, panel, path = sys.argv[1:]
g, _, _ = ho_lib.read_panel(panel)
A = np.zeros((g.shape[1], g.shape[1]))
N = np.zeros_like(A)
for start in range(0, len(g), 8192):
    _, mask, _, _, x = pairwise_inputs(g[start:start+8192])
    A += x.T @ x
    N += mask.T @ mask
np.save(path, np.trace(dcenter(A / N)))
