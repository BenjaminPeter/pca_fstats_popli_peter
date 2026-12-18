"""Fig 4 and Fig S3: errors in F2, F3 and F4 and F2 error versus PC count.
usage: graph_estimate.py REPDIR OUTPREFIX DEPTH K GID RID Q"""
import sys, os, itertools
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
d, outp, depth, k, gid, rid, Q = sys.argv[1:8]; depth, k, gid, rid, Q = int(depth), int(k), int(gid), int(rid), int(Q)
POPS = [f"pop{i}" for i in range(1, 6)]; iu = np.triu_indices(5, 1); ix = {p: i for i, p in enumerate(POPS)}
QUADS = [(a, b, c, e) for a, b, c, e in itertools.permutations(range(5), 4) if a < b and c < e and a < c]
TRIP = [(a, b, c) for a in range(5) for b, c in itertools.combinations([x for x in range(5) if x != a], 2)]
f3m = lambda F, a, b, c: (F[a, b] + F[a, c] - F[b, c]) / 2; f4m = lambda F, a, b, c, e: (F[a, e] + F[b, c] - F[a, c] - F[b, e]) / 2
def read_geno_txt(path): return np.vstack([np.frombuffer(l, dtype=np.uint8) - 48 for l in open(path, "rb").read().split(b"\n") if l]).astype(np.int8)
labels = [l.split()[2] for l in open(f"{d}/eigen.ind")]; n = len(labels)
Mm = np.zeros((n, 5))
for i, p in enumerate(labels): Mm[i, POPS.index(p)] = 1
Mm = Mm / Mm.sum(0)
X = read_geno_txt(f"{d}/eigen.geno"); S = X.shape[0]; x = X.astype(float) / 2
T = np.loadtxt(f"{d}/truth_f2.csv", delimiter=","); scale = T[iu].mean()
t4 = np.array([f4m(T, *q) for q in QUADS]); t2 = T[iu]; t3 = np.array([f3m(T, *t) for t in TRIP])
f2mat = lambda Gp: np.diag(Gp)[:, None] + np.diag(Gp)[None, :] - 2 * Gp
# ---- full-data matrices
Cp = (x - x.mean(1, keepdims=True)); Cp = Cp.T @ Cp / S                       # PPCA / classical covariance (SNP-centred)
Gh = P.dcenter(x.T @ x / S - np.diag((x * (1 - x)).mean(0)))                  # individual-level hcPCA
def classical(Cp_): return P.classical_T(P.dcenter(Cp_), Q)
Tm = {"classical PCA": classical(Cp), "PPCA": P.ppca_T(Cp, Q), "hcPCA": P.lse_T(Gh, Q)}
Atab = pd.read_csv(f"{d}/adm/f2mat_A.csv", index_col=0).loc[POPS, POPS].values
def metrics(F):
    e3 = np.array([f3m(F, *t) for t in TRIP]); e4 = np.array([f4m(F, *q) for q in QUADS])
    return dict(f2_ratio=F[iu].sum() / T[iu].sum(), f2_nrmse=np.sqrt(np.mean((F[iu] - t2) ** 2)) / scale, f3_nrmse=np.sqrt(np.mean((e3 - t3) ** 2)) / scale,
                f4_nrmse=np.sqrt(np.mean((e4 - t4) ** 2)) / scale)
key = dict(depth=depth, k=k, gid=gid, rid=rid)
rows = [dict(**key, method="ADMIXTOOLS 2", **metrics(Atab))] + [dict(**key, method=m, **metrics(f2mat(Mm.T @ t @ Mm))) for m, t in Tm.items()]
pd.DataFrame(rows).to_csv(outp + "_metrics.csv", index=False)
# ---- PC counts displayed in Figs 4 and S3
lam, U = P.eig_desc(Gh); edge = int((lam > abs(lam.min())).sum()); at2 = metrics(Atab)["f2_nrmse"]
Z = U.T @ Mm; D2 = Z[:, :, None] - Z[:, None, :]; C = np.cumsum(lam[:, None, None] * D2 ** 2, 0)
def m2(F): return dict(f2_ratio=F[iu].sum() / T[iu].sum(), f2_nrmse=np.sqrt(np.mean((F[iu] - t2) ** 2)) / scale)
qrows = [dict(method="hcPCA", q=q, **m2(C[q - 1])) for q in range(1, min(n, 20) + 1)]
xr = x - x.mean(1, keepdims=True); lp, V = P.eig_desc(xr.T @ xr / S); Zp = V.T @ Mm; Dp = (Zp[:, :, None] - Zp[:, None, :]) ** 2
for q in range(1, min(n - 2, 20) + 1): sig = lp[q:].sum() / (n - q - 1); qrows.append(dict(method="PPCA", q=q, **m2(((lp[:q] - sig)[:, None, None] * Dp[:q]).sum(0))))
xc = xr - xr.mean(0, keepdims=True); le, W = P.eig_desc(xc.T @ xc / (S - 1)); Zc = W.T @ Mm; Dc = (Zc[:, :, None] - Zc[:, None, :]) ** 2; Cc = np.cumsum(le[:, None, None] * Dc, 0)
for q in range(1, min(n - 1, 20) + 1): qrows.append(dict(method="classical PCA", q=q, **m2(Cc[q - 1])))
for r in qrows: r.update(**key, q_edge=edge, at2_nrmse=at2)
pd.DataFrame(qrows).to_csv(outp + "_qsweep.csv", index=False); print("ok", outp, "edge", edge)
