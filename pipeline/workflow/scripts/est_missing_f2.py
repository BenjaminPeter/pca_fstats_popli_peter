"""Fig. 3: refit observed-site-corrected PPCA EM at each plotted rank.
hcPCA (EM) uses the same corrected covariance with the heterozygosity term h/o subtracted and keeps the
q leading components (signed order). At rank M-1 EM reproduces the data exactly, so both EM estimators use
the observed-site-corrected (pairwise) covariance there and equal their pairwise-complete counterparts.
Classical PCA, hcPCA and the PPCA benchmark use pairwise-complete covariances.
Usage: est_missing_f2.py MASKED_PREFIX OUT.csv RUN SCENARIO QLIST EM_MAX EM_TOL
"""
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
add("pairwise", "classical PCA", qs, P.f2_signed_curve(lam, V, i1, i4, qs))
add("pairwise", "PPCA", qs, P.f2_ppca_curve(lam, V, i1, i4, qs))
# At rank M-1 the reconstruction is exact and the predictions carry no information,
# so we use the observed-site-corrected covariance A/N (as for pairwise-complete data).
A, N = Xt.T @ Xt, Of.T @ Of
h, o = (X0 * (1 - X0) * Of).sum(0), Of.sum(0)   # heterozygosity term, as in pcalib.pairwise_G
iters, tol = int(sys.argv[6]), float(sys.argv[7])
for q in qs:
    if q == M - 1:
        C = P.dcenter(A / N)
    else:
        _, it, rel, prediction = P.em_impute(Xt.T.copy(), ~O.T, q, "ppca", iters,
                                              tol=tol, return_predictions=True)
        fitted = prediction * Of.T
        C = P.dcenter(prediction @ prediction.T / S + (A - fitted @ fitted.T) / N)
        del _, prediction, fitted
    lh, Uh = P.drop_centering_mode(*P.eig_desc(P.dcenter(C - np.diag(h / o))))
    add("corrected_em_hc", "hcPCA", [q], P.f2_signed_curve(lh, Uh, i1, i4, [q]))
    l, U = P.eig_desc(C)
    add("corrected_em", "PPCA", [q], P.f2_ppca_curve(l, U, i1, i4, [q]))
G = P.pairwise_G(Xt, X0, Of, centred=True); lam, V = P.drop_centering_mode(*P.eig_desc(G))   # M-1 non-null components: q = M-1 is the full matrix
add("pairwise", "hcPCA", qs, P.f2_signed_curve(lam, V, i1, i4, qs))
oa = np.argsort(-np.abs(lam), kind="stable"); add("pairwise", "hcPCA (|eigenvalue| order)", qs, P.f2_signed_curve(lam[oa], V[:, oa], i1, i4, qs))   # components ordered by absolute eigenvalue
ok = (g[:, i1] != 9) & (g[:, i4] != 9); naive = float(np.mean(((g[ok, i1].astype(float) - g[ok, i4]) / 2.0) ** 2))
rows.append(dict(run=run, scenario=scen, strategy="naive", method="uncorrected", npcs=0, f2_per_site=naive, n_snps=S, n_ind=M, obs_X1=obs[i1], obs_X4=obs[i4], obs_mean=obs.mean()))
os.makedirs(os.path.dirname(out) or ".", exist_ok=True); pd.DataFrame(rows).to_csv(out, index=False); print("ok", out)
