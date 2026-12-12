"""Stage test (port of revision/figs/fig4_tests/hcpca_quartet/hcpca_quartet.py, one replicate).
hcPCA (all PCs) for F4(pop1_1,pop2_1;pop3_1,pop4_1) on 50%-missing data, restricted to SNPs observed in all four target
individuals ("quartet-complete"), for comparison with ADMIXTOOLS 2 f4(allsnps=TRUE) (at2_allsnps_per_run.csv).
Estimator: as rerun_missing.py method b (pairwise-complete G over all 104 individuals, SNPs centred on their observed mean,
G = dcenter(A/N - diag(h/o)), all PCs -> T = G), computed on the quartet-complete SNP subset.
Blocks / jackknife, two versions:
  at2: admixtools get_block_lengths rule on all SNPs (new block when pos - block_start >= 2e6), delete-one-block jackknife of
       admixtools (est_to_loo_dat + jack_dat_stats; weights = quartet-complete SNPs per block)
  ms : mv_lib.blocks_from_positions (2 Mb windows) + eq. bjk_var (jk_manuscript; point = mean of leave-one-block-out values),
       block sizes = quartet-complete SNPs per block (the convention of the round-3 hcPCA SEs)
usage: hcpca_quartet.py MASKED_PREFIX OUT.csv MU RUN"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pcalib import read_eigenstrat, blocks_from_positions, dcenter, f4_of_T, jk_manuscript, TARGET

def at2_block_ids(pos, blg=2e6):
    bid = np.empty(len(pos), int); b = -1; f = -1e20
    for k, p in enumerate(pos):
        if p - f >= blg: b += 1; f = p
        bid[k] = b
    return bid

def at2_jack(est_b, n_b):
    keep = n_b > 0; est_b, n_b = est_b[keep], n_b[keep].astype(float)
    rel = n_b / n_b.sum(); tot = np.sum(est_b * n_b) / n_b.sum()
    loo = (tot - est_b * rel) / (1 - rel)
    tot2 = np.sum(loo * (1 - rel)) / np.sum(1 - rel)
    h = n_b.sum() / n_b; K = len(loo)
    est = np.mean(tot2 - loo) * K + np.sum(loo * n_b) / n_b.sum()
    var = np.mean((h * tot2 - (h - 1) * loo - est) ** 2 / (h - 1))
    return est, np.sqrt(var)

def G_from(Xt, X0, Of):
    A = Xt.T @ Xt; N = Of.T @ Of; h = (X0 * (1 - X0) * Of).sum(0); o = Of.sum(0)
    return dcenter(np.where(N > 0, A / np.maximum(N, 1), 0.0) - np.diag(h / np.maximum(o, 1)))

PRE, OUT, MU, RUN = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
mu, run = MU, RUN
def one():
    g, lab, pos = read_eigenstrat(PRE)
    ii = [lab.index(p) for p in TARGET]; O = g != 9; S = g.shape[0]
    Q = O[:, ii].all(1)
    Of = O.astype(float); X0 = np.where(O, g / 2.0, 0.0); nobs = Of.sum(1)
    mus = np.divide(X0.sum(1), nobs, out=np.zeros(S), where=nobs > 0); Xt = (X0 - mus[:, None]) * Of
    Xq, X0q, Ofq = Xt[Q], X0[Q], Of[Q]
    F4_full = f4_of_T(G_from(Xq, X0q, Ofq), ii)
    # per-SNP F4 numerator of the target quartet (algebraic identity for all PCs on quartet-complete SNPs)
    p = X0q[:, ii]; num = (p[:, 0] - p[:, 1]) * (p[:, 2] - p[:, 3])
    out = dict(mu=float(mu), run=run, S=S, n_quartet=int(Q.sum()), F4_hcpca=F4_full, F4_identity=num.mean())
    # at2 blocks + admixtools jackknife; leave-one-block-out hcPCA computed from G (not from the identity)
    bid = at2_block_ids(pos)[Q]; K = bid.max() + 1
    n_b = np.bincount(bid, minlength=K); est_b = np.zeros(K)
    for b in range(K):
        if n_b[b]: est_b[b] = num[bid == b].mean()
    e, s = at2_jack(est_b, n_b); out.update(F4_at2jk=e, SE_at2jk=s, Z_at2jk=e / s, K_at2=int((n_b > 0).sum()))
    loo = np.array([f4_of_T(G_from(Xq[bid != b], X0q[bid != b], Ofq[bid != b]), ii) for b in range(K) if n_b[b]])
    loo_id = np.array([num[bid != b].mean() for b in range(K) if n_b[b]])
    out["max_abs_loo_G_vs_identity"] = np.abs(loo - loo_id).max()
    # manuscript blocks + eq. bjk_var
    cnt_all = blocks_from_positions(pos); bms = np.repeat(np.arange(len(cnt_all)), cnt_all)[Q]
    nq = np.bincount(bms, minlength=len(cnt_all)); ok = np.where(nq > 0)[0]
    th = np.array([num[bms != b].mean() for b in ok]); m_, s_ = jk_manuscript(th, nq[ok])
    out.update(F4_msjk=m_, SE_msjk=s_, Z_msjk=m_ / s_, K_ms=len(ok))
    # SNPs used by pairwise-complete hcPCA for the four cross terms of F4 (13, 14, 23, 24)
    out["frac_pairwise_cross_mean"] = np.mean([(O[:, ii[a]] & O[:, ii[b]]).mean() for a, b in ((0, 2), (0, 3), (1, 2), (1, 3))])
    out["frac_any_pair_observed"] = np.mean(np.any([O[:, ii[a]] & O[:, ii[b]] for a, b in ((0, 2), (0, 3), (1, 2), (1, 3))], 0))
    return out

out = one(); out["mu"] = float(MU)
os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True); pd.DataFrame([out]).to_csv(OUT, index=False); print("ok", OUT)
