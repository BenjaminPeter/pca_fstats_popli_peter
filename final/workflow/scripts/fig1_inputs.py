#!/usr/bin/env python3
"""Fig 1 inputs from one random-graph replicate (5 populations, 10 individuals each; default: root age 100, no admixture, graph 1, run 1).
  fig1_cov_5pop.csv                    covariance matrices of the first three individuals of each population for classical PCA (C),
                                       PPCA (T with q PCs, divisor M-q-1) and hcPCA (G), all fitted on all individuals
  fig1_eigenvalues_common_scale.csv    eigenvalues: classical, PPCA (lambda - psi), hcPCA, psi and q
usage: fig1_inputs.py EIGENSTRAT_PREFIX OUT_DIR Q   (port of the notebook step that made the published inputs from graphsim results_v3/depth100/k0/g1/run1)"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
pre, out, Q = sys.argv[1], sys.argv[2], int(sys.argv[3]); os.makedirs(out, exist_ok=True)
g, lab, pos = P.read_eigenstrat(pre); S, M = g.shape
Cp, Gh, Cc = P.complete_matrices(g); lp, Up = P.eig_desc(Cp); lh, Uh = P.eig_desc(Gh)
sel = [i for k in range(1, 6) for i in [j for j, l in enumerate(lab) if l == f"pop{k}"][:3]]; n = len(sel); L = []
for name, T in (("Classical PCA", Cp), ("PPCA", P.ppca_T(Cp, Q)), ("hcPCA", Gh)):
    Tm = T[np.ix_(sel, sel)]; L += [dict(method=name, i=a + 1, j=b + 1, cov=Tm[a, b]) for a in range(n) for b in range(n)]
pd.DataFrame(L).to_csv(os.path.join(out, "fig1_cov_5pop.csv"), index=False)
psi = P.ppca_psi(lp, Q)
pd.DataFrame(dict(PC=np.arange(1, M + 1), classical=lp, ppca=lp - psi, hcpca=lh, psi=psi, q=Q)).to_csv(os.path.join(out, "fig1_eigenvalues_common_scale.csv"), index=False)
print("S", S, "M", M, "psi", psi, "hcPCA min eigenvalue", lh.min())
