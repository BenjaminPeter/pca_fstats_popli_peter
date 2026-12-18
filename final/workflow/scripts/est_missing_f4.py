"""Stage estimate/test: individual-based F4(pop1_1,pop2_1;pop3_1,pop4_1) with missing data, one replicate (Supplementary Fig. S2).
Port of revision/manuscript_scope/rerun_missing/rerun_missing.py, final paths only. Blocks = 2 Mb windows; point estimate = mean of
leave-one-block-out values, Z = point/SE (eq. bjk_var), from per-block sums (no refit from genotypes).
Methods (method column):
  a_complete_hcPCA_all            complete data, all PCs (reference F4)
  b_pairwise_hcPCA_{9,all}         pairwise-complete hcPCA (SNPs centred on observed mean)
  e_obscorr_PPCA_9                 observed-site-corrected PPCA (divisor M-q-1)
  f_EM_PPCA9_PPCA_9                PPCA (q = 9) on observed-site-corrected EM products (only if EM_MAX > 0): EM runs until the relative change of the imputed entries is
                                   below EM_TOL (checked every 10 iterations) or EM_MAX iterations; SEs hold predictions fixed
  g_EM_PPCA9_hcPCA_9               hcPCA (q = 9) on the same PPCA EM products, heterozygosity-corrected with diag(h/o): PPCA EM only supplies
                                   predictions; the corrected covariance is unbiased for any predictor, and the correction is applied once
  q_edge (column)                  number of eigenvalues > |lambda_min| of the pairwise hcPCA matrix (reported only)
usage: est_missing_f4.py COMPLETE_PREFIX MASKED_PREFIX MU RUN OUT.csv EM_MAX EM_TOL"""
import sys, os, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "2")
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
cpre, mpre, mu, run, out, em_max, em_tol = sys.argv[1:8]; run = int(run); em_max = int(em_max); em_tol = float(em_tol); t0 = time.time()
gc, lab, pos = P.read_eigenstrat(cpre); g, lab2, pos2 = P.read_eigenstrat(mpre)
assert lab == lab2 and np.array_equal(pos, pos2); O = g != 9; assert (gc[O] == g[O]).all()
S, M = g.shape; cnt = P.blocks_from_positions(pos); K = len(cnt); starts, ends = P.block_ranges(cnt)
ii = [lab.index(p) for p in P.TARGET]; f4 = lambda T: P.f4_of_T(T, ii)
bs = lambda Z, W=None: np.stack([Z[s:e].T @ (Z[s:e] if W is None else W[s:e]) for s, e in zip(starts, ends)])
bv = lambda z: np.stack([z[s:e].sum(0) for s, e in zip(starts, ends)])
Xc_ = gc / 2.0; Acb = bs(Xc_); hcb = bv(Xc_ * (1 - Xc_))
_, Of, X0, mus, Xt = P.pairwise_inputs(g)
Atb = bs(Xt); Nb = bs(Of); hb = bv(X0 * (1 - X0) * Of); ob = bv(Of)
em = {}
if em_max > 0:
    XtT = np.ascontiguousarray(Xt.T); missT = ~O.T
    for kind in ("ppca",):
        Xi, it, rel, pred = P.em_impute(XtT, missT, 9, kind, em_max, tol=em_tol,
                                       return_predictions=True)
        del Xi
        pred = pred.T
        em[(kind, 9)] = dict(Ib=bs(pred), Ob=bs(pred * Of), it=it, rel=rel)
        del pred
    del XtT
def mats(drop):
    sub = (lambda Z: Z.sum(0)) if drop is None else (lambda Z: Z.sum(0) - Z[drop]); n = S if drop is None else S - cnt[drop]
    A, N, h, o = sub(Atb), sub(Nb), sub(hb), sub(ob)
    r = {"complete": P.dcenter(sub(Acb) / n - np.diag(sub(hcb) / n)), "pw_c": P.dcenter(A / N - np.diag(h / o)), "obs_cov": P.dcenter(A / N)}
    for (kind, q), e in em.items():
        # All-site prediction plus mean product error on jointly observed sites.
        # Hold predictions fixed, but recompute both means in each jackknife sample.
        C = sub(e["Ib"]) / n + (A - sub(e["Ob"])) / N
        r[f"em_{kind}{q}_cov"] = P.dcenter(C)
        r[f"em_{kind}{q}_hc"] = P.dcenter(C - np.diag(h / o))
    return r
Cf = mats(None)
lam = np.linalg.eigvalsh(Cf["pw_c"])[::-1]; qe = int((lam > abs(lam.min())).sum())
ests = {"a_complete_hcPCA_all": ("complete", P.lse_T, None)}
for lab_, q in (("9", 9), ("all", None)): ests[f"b_pairwise_hcPCA_{lab_}"] = ("pw_c", P.lse_T, q)
ests["e_obscorr_PPCA_9"] = ("obs_cov", P.ppca_T, 9)
if em_max > 0: ests["f_EM_PPCA9_PPCA_9"] = ("em_ppca9_cov", P.ppca_T, 9)
if em_max > 0: ests["g_EM_PPCA9_hcPCA_9"] = ("em_ppca9_hc", P.lse_T, 9)
Cl = [mats(b) for b in range(K)]; ref = f4(Cf["complete"]); rows = []
emi = {f"em_iters_{k}{q}": v["it"] for (k, q), v in em.items()}; emr = {f"em_relF_{k}{q}": v["rel"] for (k, q), v in em.items()}
for name, (key, fn, q) in ests.items():
    th = np.array([f4(fn(C[key], q)) for C in Cl]); m_, s_ = P.jk_manuscript(th, cnt)
    rows.append(dict(mu=float(mu), run=run, method=name, q=(q if q is not None else M), f4_full=f4(fn(Cf[key], q)), f4_jk=m_, se=s_, z=m_ / s_,
                     ref=ref, S=S, K=K, q_edge=qe, **emi, **emr))
for r in rows:
    r["secs"] = time.time() - t0
    r["em_max_iters"] = em_max; r["em_tol"] = em_tol
os.makedirs(os.path.dirname(out) or ".", exist_ok=True); pd.DataFrame(rows).to_csv(out, index=False); print("ok", out, round(time.time() - t0), "s")
