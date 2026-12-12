"""Stage estimate/test: one random-graph replicate -> per-replicate metrics for Fig 5 B (error by depth), C (error vs q - edge),
D (Z calibration) from complete data.  Port of verify/simulations/s3_graphsim_recompute.py (metric definitions), fig5_graphs/work/qsweep_edge.py
and graph_z_q4.py, using the individual-level and population-level hcPCA, PPCA (divisor M-q-1) and classical PCA of pcalib.
Methods: classical PCA / PPCA / hcPCA at q = Q; hcPCA all PCs; population-level hcPCA (= ADMIXTOOLS 2 estimator, same 50 equal-SNP blocks);
ADMIXTOOLS 2 (adjust_pseudohaploid=FALSE, poly_only=FALSE, 2 Mb blocks; all 15 F4 per replicate, paired with the 15 F4 of the PCA methods).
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
bid, K = P.blocks_equal_snps([l.split()[1] for l in open(f"{d}/eigen.snp")], 50); cnt = np.bincount(bid, minlength=K).astype(float)
# ---- full-data matrices
Cp = (x - x.mean(1, keepdims=True)); Cp = Cp.T @ Cp / S                       # PPCA / classical covariance (SNP-centred)
Gh = P.dcenter(x.T @ x / S - np.diag((x * (1 - x)).mean(0)))                  # individual-level hcPCA
Hn = np.eye(n) - 1.0 / n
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
# ---- Z calibration (50 equal-SNP blocks, 15 F4)
CA = np.array([[1 if i == a else -1 if i == b else 0 for i in range(5)] for a, b, c, e in QUADS], float)
CB = np.array([[1 if i == c else -1 if i == e else 0 for i in range(5)] for a, b, c, e in QUADS], float)
f4pop = lambda Gp: np.einsum("qi,ij,qj->q", CA, Gp, CB)
Ab = np.stack([x[bid == b].T @ x[bid == b] for b in range(K)]); sb = np.stack([x[bid == b].sum(0) for b in range(K)]); hb = np.stack([(x * (1 - x))[bid == b].sum(0) for b in range(K)])
At, st_, ht = Ab.sum(0), sb.sum(0), hb.sum(0); Ntot = float(S)
def Cp_from(A, s_, N):  # SNP-centred covariance from sums: (1/N) sum_s (x_s - xbar_s)(x_s - xbar_s)^T with xbar_s over individuals -> via H A H
    return Hn @ A @ Hn / N
def Cc_from(A, s_, N):  # doubly centred, divisor N-1 (prcomp on SNP-centred data)
    return (Hn @ A @ Hn - np.outer(Hn @ s_, Hn @ s_) / N) / (N - 1)
def Gh_from(A, h_, N): return P.dcenter(A / N - np.diag(h_ / N))
def est(A, s_, h_, N, which):
    if which == "classical PCA": return P.classical_T(Cc_from(A, s_, N), Q)
    if which == "PPCA": return P.ppca_T(Hn @ A @ Hn / N, Q)
    if which == "hcPCA": return P.lse_T(Gh_from(A, h_, N), Q)
    return Gh_from(A, h_, N)
zrows = []
for which in ("classical PCA", "PPCA", "hcPCA", "hcPCA (all PCs)"):
    Gf = est(At, st_, ht, Ntot, which); Gl = [est(At - Ab[b], st_ - sb[b], ht - hb[b], Ntot - cnt[b], which) for b in range(K)]
    f4f = f4pop(Mm.T @ Gf @ Mm); f4j, se = P.jk_vec(np.array([f4pop(Mm.T @ C @ Mm) for C in Gl]), cnt)
    for i in range(len(QUADS)): zrows.append(dict(**key, method=which, stat=i, truth=t4[i], f4_full=f4f[i], f4_jk=f4j[i], se=se[i], z=(f4j[i] - t4[i]) / se[i], mean_truth_f2=scale))
o = (X != 9); xx = np.where(o, X, 0).astype(float); pops = [np.where(Mm[:, j] > 0)[0] for j in range(5)]
cntp = np.stack([xx[:, ii].sum(1) for ii in pops], 1); nh = np.stack([2 * o[:, ii].sum(1) for ii in pops], 1).astype(float)
ok = nh >= 2; p = np.where(ok, cntp / np.maximum(nh, 1), 0.0); hh = np.where(ok, p * (1 - p) / np.maximum(nh - 1, 1), 0.0); okf = ok.astype(float)
Apb = np.stack([p[bid == b].T @ p[bid == b] for b in range(K)]); Npb = np.stack([okf[bid == b].T @ okf[bid == b] for b in range(K)])
hpb = np.stack([hh[bid == b].sum(0) for b in range(K)]); opb = np.stack([okf[bid == b].sum(0) for b in range(K)])
popG = lambda A, N, h, o_: A / N - np.diag(h / o_)
Gf = popG(Apb.sum(0), Npb.sum(0), hpb.sum(0), opb.sum(0)); Gl = [popG(Apb.sum(0) - Apb[b], Npb.sum(0) - Npb[b], hpb.sum(0) - hpb[b], opb.sum(0) - opb[b]) for b in range(K)]
f4f = f4pop(Gf); f4j, se = P.jk_vec(np.array([f4pop(C) for C in Gl]), cnt)
for i in range(len(QUADS)): zrows.append(dict(**key, method="population-level hcPCA", stat=i, truth=t4[i], f4_full=f4f[i], f4_jk=f4j[i], se=se[i], z=(f4j[i] - t4[i]) / se[i], mean_truth_f2=scale))
ad = pd.read_csv(f"{d}/adm/f4_A.csv")
for i, r in ad.iterrows():
    a_, b_, c_, e_ = ix[r.pop1], ix[r.pop2], ix[r.pop3], ix[r.pop4]; tt = f4m(T, a_, b_, c_, e_)
    zrows.append(dict(**key, method="ADMIXTOOLS 2", stat=i, truth=tt, f4_full=r.est, f4_jk=np.nan, se=r.se, z=(r.est - tt) / r.se, mean_truth_f2=scale))
pd.DataFrame(zrows).to_csv(outp + "_z.csv", index=False)
# ---- q sweep relative to the noise edge
lam, U = P.eig_desc(Gh); edge = int((lam > abs(lam.min())).sum()); at2 = metrics(Atab)["f2_nrmse"]
Z = U.T @ Mm; D2 = Z[:, :, None] - Z[:, None, :]; C = np.cumsum(lam[:, None, None] * D2 ** 2, 0)
def m2(F): return dict(f2_ratio=F[iu].sum() / T[iu].sum(), f2_nrmse=np.sqrt(np.mean((F[iu] - t2) ** 2)) / scale)
qrows = [dict(method="hcPCA", q=q, **m2(C[q - 1])) for q in range(1, n + 1)]
xr = x - x.mean(1, keepdims=True); lp, V = P.eig_desc(xr.T @ xr / S); Zp = V.T @ Mm; Dp = (Zp[:, :, None] - Zp[:, None, :]) ** 2
for q in range(1, n - 1): sig = lp[q:].sum() / (n - q - 1); qrows.append(dict(method="PPCA", q=q, **m2(((lp[:q] - sig)[:, None, None] * Dp[:q]).sum(0))))
xc = xr - xr.mean(0, keepdims=True); le, W = P.eig_desc(xc.T @ xc / (S - 1)); Zc = W.T @ Mm; Dc = (Zc[:, :, None] - Zc[:, None, :]) ** 2; Cc = np.cumsum(le[:, None, None] * Dc, 0)
for q in range(1, n): qrows.append(dict(method="classical PCA", q=q, **m2(Cc[q - 1])))
for r in qrows: r.update(**key, q_edge=edge, at2_nrmse=at2)
pd.DataFrame(qrows).to_csv(outp + "_qsweep.csv", index=False); print("ok", outp, "edge", edge)
