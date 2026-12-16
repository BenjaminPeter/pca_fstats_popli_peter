#!/usr/bin/env python3
"""Ancient panel (Fig 6) vs the same panel with pseudo-haploid present-day individuals (figdata_ph): one row per method and statistic.
  pc_r:        per PC (1-8), correlation over individuals of the PC score in the two panels (all / present-day / ancient individuals)
  pc_scale:    ratio of the PC's standard deviation (pseudo-haploid / published)
  procrustes:  similarity of PCs 1-8 after orthogonal Procrustes with scaling (1 = identical configuration up to rotation and scale)
  fst, pct:    F_ST of the panel subtitle and per-PC share of observed variance (PC1, PC2)
  f2_r_*:      correlation of population F2 from the PCs (2, 10, all PCs) with ADMIXTOOLS 2 on the same panel, and with ADMIXTOOLS 2 on the published panel
  f2_ratio:    median ratio F2(pseudo-haploid) / F2(published) of the same estimator
usage: pseudohaploid_compare.py FIGDATA FIGDATA_PH OUT.csv"""
import sys, os, numpy as np, pandas as pd
d0, d1, out = sys.argv[1:4]; R = []
rd = lambda d, f: pd.read_csv(os.path.join(d, f))
S0, S1 = rd(d0, "ancient_pcstrip.csv"), rd(d1, "ancient_pcstrip.csv")
for m in S0.method.unique():
    a = S0[S0.method == m].pivot(index="id", columns="PC", values="value"); b = S1[S1.method == m].pivot(index="id", columns="PC", values="value").loc[a.index]
    anc = S0[(S0.method == m) & (S0.PC == 1)].set_index("id").ancient.loc[a.index].astype(str).str.upper().eq("TRUE").to_numpy()
    for k in a.columns:
        for sub, sel in (("all", np.ones(len(a), bool)), ("present-day", ~anc), ("ancient", anc)):
            R.append(dict(method=m, stat="pc_r", PC=k, subset=sub, value=np.corrcoef(a[k][sel], b[k][sel])[0, 1]))
        R.append(dict(method=m, stat="pc_scale", PC=k, subset="all", value=b[k].std() / a[k].std()))
    X = a.to_numpy() - a.to_numpy().mean(0); Y = b.to_numpy() - b.to_numpy().mean(0)
    s = np.linalg.svd(X.T @ Y, compute_uv=False).sum(); R.append(dict(method=m, stat="procrustes", PC="1-8", subset="all", value=s / np.sqrt((X ** 2).sum() * (Y ** 2).sum())))
    for sub, sel in (("present-day", ~anc), ("ancient", anc)):
        Xs, Ys = X[sel] - X[sel].mean(0), Y[sel] - Y[sel].mean(0); s = np.linalg.svd(Xs.T @ Ys, compute_uv=False).sum()
        R.append(dict(method=m, stat="procrustes", PC="1-8", subset=sub, value=s / np.sqrt((Xs ** 2).sum() * (Ys ** 2).sum())))
B0, B1 = rd(d0, "anc_biplot_v66.csv"), rd(d1, "anc_biplot_v66.csv")
for m in B0.method.unique():
    for tag, B in (("published", B0), ("pseudohaploid", B1)):
        r = B[B.method == m].iloc[0]
        R += [dict(method=m, stat="fst", PC="", subset=tag, value=r.fst), dict(method=m, stat="pct", PC=1, subset=tag, value=r.pct1), dict(method=m, stat="pct", PC=2, subset=tag, value=r.pct2)]
F0, F1 = rd(d0, "anc_f2_v66.csv"), rd(d1, "anc_f2_v66.csv"); assert (F0.pop1 == F1.pop1).all() and (F0.pop2 == F1.pop2).all()
R.append(dict(method="ADMIXTOOLS 2", stat="f2_r_published_at2", PC="", subset="all", value=np.corrcoef(F1.at2_f2, F0.at2_f2)[0, 1]))
R.append(dict(method="ADMIXTOOLS 2", stat="f2_ratio", PC="", subset="all", value=np.median(F1.at2_f2 / F0.at2_f2)))
for m, cols in (("smartpca", ["smartpca_2", "smartpca_10"]), ("hcPCA (group heterozygosity)", ["hcgind_2", "hcgind_10", "hcgind_all"]), ("PPCA", ["ppind_2", "ppind_10", "ppind_all"])):
    for c in cols:
        q = c.split("_")[-1]
        for tag, F in (("published", F0), ("pseudohaploid", F1)):
            R.append(dict(method=m, stat="f2_r_same_panel_at2", PC=q, subset=tag, value=np.corrcoef(F[c], F.at2_f2)[0, 1]))
            R.append(dict(method=m, stat="f2_rmse_same_panel_at2", PC=q, subset=tag, value=np.sqrt(((F[c] - F.at2_f2) ** 2).mean())))
        R.append(dict(method=m, stat="f2_r_published_at2", PC=q, subset="pseudohaploid", value=np.corrcoef(F1[c], F0.at2_f2)[0, 1]))
        R.append(dict(method=m, stat="f2_ratio", PC=q, subset="pseudohaploid/published", value=np.median(F1[c] / F0[c])))
R = pd.DataFrame(R); R.to_csv(out, index=False)
with pd.option_context("display.width", 200, "display.max_rows", 500): print(R[R.stat != "pc_r"].to_string(index=False)); print(R[(R.stat == "pc_r")].pivot_table(index=["method", "PC"], columns="subset", values="value").round(4))
