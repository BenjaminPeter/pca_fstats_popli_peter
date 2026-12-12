"""Stage estimate: F3(X8; X2, X3) at q = Q for classical PCA, PPCA (M-q-1) and hcPCA, population- and individual-based (Fig 2D, second statistic).
Same estimators as est_complete.py (copied set-up). usage: est_f3y.py PREFIX OUT.csv Q"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
prefix, out, Q = sys.argv[1:4]; Q = int(Q)
g, lab, pos = P.read_eigenstrat(prefix); S, M = g.shape
Cp, Gh, Cc = P.complete_matrices(g)
lp, Up = P.eig_desc(Cp); lh, Uh = P.eig_desc(Gh); lc, Uc = P.eig_desc(Cc)
designs = {"Population-based": P.groups_pop(lab), "Individual-based": P.groups_ind(lab)}
Ts = {"PPCA": P.ppca_T(Cp, Q), "hcPCA": P.lse_T(Gh, Q), "hcPCA (all PCs)": Gh, "classical PCA": P.classical_T(Cc, Q)}
def grp(d):   # groups (X8, X2, X3)
    if d.startswith("Population"): return [np.where(np.array([l.split("_")[0] for l in lab]) == f"pop{k}")[0] for k in (8, 2, 3)]
    return [np.array([lab.index(f"pop{k}_1")]) for k in (8, 2, 3)]
rows = []
for d in designs:
    for m in ("classical PCA", "hcPCA", "PPCA"):
        f = P.f2_from_T(Ts[m], grp(d)); rows.append(dict(design=d, method=m, q=Q, f3y=(f[0, 1] + f[0, 2] - f[1, 2]) / 2))
os.makedirs(os.path.dirname(out) or ".", exist_ok=True); pd.DataFrame(rows).to_csv(out, index=False); print("ok", out)
