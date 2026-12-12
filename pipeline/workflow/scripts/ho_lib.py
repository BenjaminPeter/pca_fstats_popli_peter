"""Human Origins helpers: EIGENSTRAT reading, 5 Mb windows per chromosome (as ppca_stream.make_blocks / verify 03e),
streaming per-block sums for the obs_lib estimators (port of rerun_missing.py), population aggregation of individual T."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from obslib import dcenter, eig_desc, lse_T, ppca_T, edge_q  # noqa: F401
R = os.environ.get("AADR_PANELS", ".")   # directory of the EIGENSTRAT panels; scripts set ho_lib.R

def read_panel(ds):
    ind = pd.read_csv(f"{R}/{ds}.ind", sep=r"\s+", header=None, names=["id", "sex", "pop"]); M = len(ind)
    snp = pd.read_csv(f"{R}/{ds}.snp", sep=r"\s+", header=None, names=["id", "chr", "g", "pos", "a", "b"])
    raw = np.fromfile(f"{R}/{ds}.geno", dtype=np.uint8).reshape(-1, M + 1); assert (raw[:, M] == 10).all() and len(raw) == len(snp)
    g = (raw[:, :M] - 48).astype(np.int8); del raw
    return g, ind, snp

def blocks_5mb(snp, W=5e6):
    sizes = []
    for c, d in snp.groupby("chr", sort=False):
        w = (d.pos.values // W).astype(int); assert np.all(np.diff(w) >= 0); _, cnt = np.unique(w, return_counts=True); sizes += list(cnt)
    return np.array(sizes)

def one_block(gb):
    """per-block sums exactly as obs_lib.block_sums / rerun_missing.one()"""
    O = gb != 9; Of = O.astype(np.float64); X0 = np.where(O, gb / 2.0, 0.0)
    nobs = Of.sum(1); mus = np.divide(X0.sum(1), nobs, out=np.zeros(len(gb)), where=nobs > 0)
    Xt = (X0 - mus[:, None]) * Of
    return Xt.T @ Xt, Of.T @ Of, (X0 * (1 - X0) * Of).sum(0), Of.sum(0)

def totals(g, cnt):
    ends = np.cumsum(cnt); starts = ends - cnt; M = g.shape[1]
    A = np.zeros((M, M)); N = np.zeros((M, M)); h = np.zeros(M); o = np.zeros(M)
    for s, e in zip(starts, ends):
        a, n, hh, oo = one_block(g[s:e]); A += a; N += n; h += hh; o += oo
    return A, N, h, o

def mats_from(A, N, h, o):
    return {"pw_c": dcenter(A / N - np.diag(h / o)), "obs_cov": dcenter(A / N)}

def pop_index(ind):
    return {p: np.where(ind["pop"].values == p)[0] for p in ind["pop"].unique()}

def pop_w(T, I):
    """within-population mean of T over distinct pairs (self terms excluded); single individual: T_ii"""
    if len(I) == 1: return T[I[0], I[0]]
    S = T[np.ix_(I, I)]; return (S.sum() - np.trace(S)) / (len(I) * (len(I) - 1))

def pop_f2(T, I, J): return pop_w(T, I) + pop_w(T, J) - 2 * T[np.ix_(I, J)].mean()
def pop_f3(T, I, J, K): return 0.5 * (pop_f2(T, I, J) + pop_f2(T, I, K) - pop_f2(T, J, K))
