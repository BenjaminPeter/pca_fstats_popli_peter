# Stage realdata helper (port of fig6_neandertal/scripts_v2/obs_lib.py; estimators imported from pcalib)
"""Port of the missing-data estimators of revision/manuscript_scope/rerun_missing/rerun_missing.py (lines ~59-115),
estimators (b) pairwise centred LSE = pairwise hcPCA and (e) observed-site-corrected PPCA, plus helpers.
Sums are accumulated per block exactly as in rerun_missing.one(): x = genotype/2, O = observed, mus = per-SNP observed mean,
Xt = (x - mus) * O;  A_b = Xt^T Xt, N_b = O^T O (jointly observed SNPs), h_b = sum x(1-x) O, o_b = sum O.
  hcPCA  G = dcenter(A/N - diag(h/o));   T = G (all PCs) or top-q eigen-truncation (lse_T)
  PPCA   C = dcenter(A/N);  T = U_q (Lambda_q - psi) U_q^T, psi = sum_{k>q} lambda_k / divisor, divisor M-q-1 (default) or M-q
         (rerun_missing used mv_lib.ppca_T, i.e. M-q; noise_div='M-q' reproduces it).
Leave-one-block-out: subtract block sums (exact for these sum-based estimators); jackknife = mv_lib.jk_manuscript
(point = mean of leave-one-out estimates, V = 1/K sum (S-s_b)/s_b (theta_b - mean)^2)."""
import sys, numpy as np
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pcalib import dcenter, eig_desc, lse_T, f4_of_T, jk_manuscript, blocks_from_positions, read_eigenstrat  # noqa: F401

def block_sums(g, cnt, dtype=np.float64):
    """g: S x M int genotypes (0/1/2, 9 = missing); cnt: SNPs per block (consecutive). Returns dict of per-block sums."""
    ends = np.cumsum(cnt); starts = ends - cnt; M = g.shape[1]; K = len(cnt)
    A = np.zeros((K, M, M), dtype); N = np.zeros((K, M, M), dtype); h = np.zeros((K, M)); o = np.zeros((K, M))
    for b, (s, e) in enumerate(zip(starts, ends)):
        gb = g[s:e]; O = gb != 9; Of = O.astype(dtype); X0 = np.where(O, gb / 2.0, 0.0)
        nobs = Of.sum(1); mus = np.divide(X0.sum(1), nobs, out=np.zeros(len(gb)), where=nobs > 0)
        Xt = ((X0 - mus[:, None]) * Of).astype(dtype)
        A[b] = Xt.T @ Xt; N[b] = Of.T @ Of; h[b] = (X0 * (1 - X0) * Of).sum(0); o[b] = Of.sum(0)
    return dict(A=A, N=N, h=h, o=o, cnt=np.asarray(cnt))

def mats(bsum, drop=None):
    sub = (lambda Z: Z.sum(0)) if drop is None else (lambda Z: Z.sum(0) - Z[drop])
    A, N, h, o = (sub(bsum[k]).astype(np.float64) for k in ("A", "N", "h", "o"))
    return {"pw_c": dcenter(A / N - np.diag(h / o)), "obs_cov": dcenter(A / N)}

def edge_q(G):
    lam = np.linalg.eigvalsh(G)[::-1]; return int((lam > abs(lam.min())).sum())

def ppca_T(C, q, noise_div="M-q-1"):
    lam, U = eig_desc(C); M = len(lam); div = M - q - 1 if noise_div == "M-q-1" else M - q
    if div <= 0: raise ValueError(f"divisor {div} <= 0")
    psi = lam[q:].sum() / div
    return (U[:, :q] * (lam[:q] - psi)) @ U[:, :q].T

def f2_of_T(T, i, j): return T[i, i] + T[j, j] - 2 * T[i, j]
def f3_of_T(T, a, b, c): return T[a, a] - T[a, b] - T[a, c] + T[b, c]   # F3(a; b, c)

def jackknife(bsum, stat_fn):
    """stat_fn(mats_dict) -> 1-d array. Returns full-data value, jackknife mean, SE (eq. bjk_var)."""
    full = np.asarray(stat_fn(mats(bsum)))
    th = np.array([stat_fn(mats(bsum, b)) for b in range(len(bsum["cnt"]))])
    cnt = bsum["cnt"]; m = th.mean(0); S = cnt.sum(); K = len(cnt)
    se = np.sqrt((((S - cnt) / cnt)[:, None] * (th - m) ** 2).sum(0) / K)
    return full, m, se
