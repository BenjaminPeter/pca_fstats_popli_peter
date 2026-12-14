"""Stage estimate: F2(X1,X4) against number of PCs under missing data (Fig 3 C-F), one replicate.
Strategies (final code paths only): pairwise-complete (observed-site-corrected classical PCA / PPCA, divisor M-q-1 / hcPCA, signed order)
and mean imputation with per-pair site correction (identical to pairwise-complete for classical PCA and PPCA; check stored). Plus the uncorrected (naive)
F2(X1,X4) = mean over SNPs observed in both of (x1-x4)^2.
Port of lse_pairwise/scenarios.py + naive_f2.py (EMU and mean-imputation rows removed). Per-site scale (over all SNPs).
usage: est_missing_f2.py MASKED_PREFIX OUT.csv RUN SCENARIO QLIST"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
pre, out, run, scen, qlist = sys.argv[1:6]
g, lab, pos = P.read_eigenstrat(pre); S, M = g.shape; run = int(run)
qs = sorted({int(x) for x in qlist.split(",") if int(x) < M - 1} | {M - 1})
O, Of, X0, mus, Xt = P.pairwise_inputs(g)
i1, i4 = lab.index("pop1_1"), lab.index("pop4_1")
rows = []; obs = O.mean(0)
def add(strategy, method, qq, vals):
    for q, v in zip(qq, vals): rows.append(dict(run=run, scenario=scen, strategy=strategy, method=method, npcs=q, f2_per_site=v, n_snps=S, n_ind=M, obs_X1=obs[i1], obs_X4=obs[i4], obs_mean=obs.mean()))
# pairwise-complete family
Cobs = P.observed_site_cov(Xt, Of); lam, V = P.eig_desc(Cobs)
add("pairwise", "classical PCA", qs, P.f2_signed_curve(lam, V, i1, i4, qs)); add("pairwise", "PPCA", qs, P.f2_ppca_curve(lam, V, i1, i4, qs))
G = P.pairwise_G(Xt, X0, Of, centred=True); lam, V = P.drop_centering_mode(*P.eig_desc(G))   # M-1 non-null components: q = M-1 is the full matrix
add("pairwise", "hcPCA", qs, P.f2_signed_curve(lam, V, i1, i4, qs))
oa = np.argsort(-np.abs(lam), kind="stable"); add("pairwise", "hcPCA (|eigenvalue| order)", qs, P.f2_signed_curve(lam[oa], V[:, oa], i1, i4, qs))   # components ordered by absolute eigenvalue
# Mean imputation, corrected for the number of sites: missing entries of the SNP-centred matrix are set to 0 (= the observed mean), and every covariance entry is divided
# by the number of SNPs observed in both individuals instead of S. This is algebraically the pairwise-complete (observed-site-corrected) covariance, so classical PCA and
# PPCA give identical curves; the maximum difference is stored as a check (strategy "meanimp_check").
Ximp = Xt.copy(); Cmi = (Ximp.T @ Ximp / S) / ((Of.T @ Of) / S); Cmi = P.dcenter(Cmi)
lam2, V2 = P.eig_desc(Cmi)
chk = max(np.max(np.abs(np.array(P.f2_signed_curve(lam2, V2, i1, i4, qs)) - np.array(P.f2_signed_curve(lam, V, i1, i4, qs)))),
          np.max(np.abs(np.array(P.f2_ppca_curve(lam2, V2, i1, i4, qs)) - np.array(P.f2_ppca_curve(lam, V, i1, i4, qs)))))
rows.append(dict(run=run, scenario=scen, strategy="meanimp_check", method="max_abs_diff_vs_pairwise", npcs=0, f2_per_site=float(chk), n_snps=S, n_ind=M, obs_X1=obs[i1], obs_X4=obs[i4], obs_mean=obs.mean()))
ok = (g[:, i1] != 9) & (g[:, i4] != 9); naive = float(np.mean(((g[ok, i1].astype(float) - g[ok, i4]) / 2.0) ** 2))
rows.append(dict(run=run, scenario=scen, strategy="naive", method="uncorrected", npcs=0, f2_per_site=naive, n_snps=S, n_ind=M, obs_X1=obs[i1], obs_X4=obs[i4], obs_mean=obs.mean()))
os.makedirs(os.path.dirname(out) or ".", exist_ok=True); pd.DataFrame(rows).to_csv(out, index=False); print("ok", out)
