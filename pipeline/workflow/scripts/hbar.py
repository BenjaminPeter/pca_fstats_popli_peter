#!/usr/bin/env python3
"""Mean over SNPs of p(1-p) (p = allele frequency over all individuals of a panel, SNPs observed in >= 2 individuals): the allelic variance
H-bar of the F_ST units (Methods, "Variance explained and F_ST").  usage: hbar.py PANEL_DIR OUT.csv PANEL [PANEL ...]"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ho_lib
pdir, out, panels = sys.argv[1], sys.argv[2], sys.argv[3:]; ho_lib.R = pdir; rows = []
for n in panels:
    g, ind, snp = ho_lib.read_panel(n); S, M = g.shape; H = 0.0; ns = 0
    for s in range(0, S, 20000):
        gb = g[s:s + 20000]; Ob = gb != 9; nobs = Ob.sum(1); x = np.where(Ob, gb, 0) / 2.0
        ok = nobs > 1; p = x.sum(1)[ok] / nobs[ok]; H += (p * (1 - p)).sum(); ns += ok.sum()
    rows.append(dict(panel=n, M=M, S=S, Hbar=H / ns)); print(n, M, H / ns, flush=True)
pd.DataFrame(rows).to_csv(out, index=False)
