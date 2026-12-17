"""Core estimators shared by all Python stages (final code paths only).

Derived from revision/verify/methods/scripts/mv_lib.py, revision/figs/tableS1_q9/tableS1_q9.py,
revision/manuscript_scope/rerun_missing/rerun_missing.py, scenarios.py and rerun_rank/rank_z_graphs.py.
Conventions: per-site (intensive) scale, x = genotype/2, individuals are columns, SNPs are rows.
 * PPCA: noise variance psi = sum of the M-q-1 smallest eigenvalues / (M-q-1)  (divisor M-q-1; one eigenvalue is 0 from centring)
 * hcPCA (a.k.a. LSE): G = double-centred( X'X/S - diag(h) ), signed eigenvalue order, top-q or all PCs
 * pairwise-complete hcPCA (missing data): SNPs centred on observed mean, G = dcenter(A/N - diag(h/o))
 * observed-site-corrected PPCA / classical PCA: C = dcenter(A/N) (no heterozygosity correction)
 * population-level hcPCA: allele-frequency decomposition with p(1-p)/(n_hap-1) self-term correction
 * block jackknife from per-block sums (eq. bjk_var: point = mean of leave-one-block-out values)
"""
import os, numpy as np

TARGET = ("pop1_1", "pop2_1", "pop3_1", "pop4_1")

# ---------------------------------------------------------------- I/O
def read_eigenstrat(prefix):
    """geno (S x M int8, 9 = missing), labels (col 3 of .ind), positions (col 4 of .snp)."""
    ind = [l.split() for l in open(prefix + ".ind")]; M = len(ind)
    snp = [l.split() for l in open(prefix + ".snp")]; S = len(snp)
    raw = np.fromfile(prefix + ".geno", dtype=np.uint8).reshape(S, M + 1)
    assert (raw[:, M] == 10).all(), "unexpected EIGENSTRAT row length"
    g = (raw[:, :M] - 48).astype(np.int8)
    assert set(np.unique(g)) <= {0, 1, 2, 9}
    return g, [r[2] for r in ind], np.array([float(s[3]) for s in snp])

def write_eigenstrat_geno(path, g):
    with open(path, "wb") as fh:
        fh.write(b"".join(bytes((g[i] + 48).astype(np.uint8)) + b"\n" for i in range(g.shape[0])))

def blocks_from_positions(pos, interval=2e6):
    """2 Mb windows (right-closed bins, empty windows dropped) -> SNP counts per block."""
    bounds = np.arange(0, pos[-1] - 1e-9, interval)
    bid = np.searchsorted(bounds, pos, side="left")
    _, cnt = np.unique(bid, return_counts=True)
    return cnt

# ---------------------------------------------------------------- linear algebra
def dcenter(G):
    r = G.mean(1); return G - r[:, None] - r[None, :] + G.mean()

def eig_desc(C):
    lam, U = np.linalg.eigh(C); return lam[::-1], U[:, ::-1]

def ppca_psi(lam, q):
    """noise variance with divisor M-q-1."""
    M = len(lam); return lam[q:].sum() / (M - q - 1)

def ppca_T(C, q, divisor="M-q-1"):
    lam, U = eig_desc(C); d = (len(lam) - q - 1) if divisor == "M-q-1" else (len(lam) - q)
    psi = lam[q:].sum() / d
    return (U[:, :q] * (lam[:q] - psi)) @ U[:, :q].T

def lse_T(G, q=None):
    if q is None: return G
    lam, U = eig_desc(G); return (U[:, :q] * lam[:q]) @ U[:, :q].T

def classical_T(C, q):
    lam, U = eig_desc(C); return (U[:, :q] * lam[:q]) @ U[:, :q].T

def f4_of_T(T, i): return T[i[0], i[2]] - T[i[0], i[3]] - T[i[1], i[2]] + T[i[1], i[3]]

# ---------------------------------------------------------------- statistics from a PC-space matrix T
STATS = ["f2(X1,X2)", "f2(X3,X4)", "f2(X2,X3)", "f2(X1,X4)", "f3(X1;X3,X4)", "f3(X4;X1,X2)", "f4(X1,X3;X2,X4)"]

def f2_from_T(T, groups):
    """groups: list of index arrays; group coordinate = mean over members. returns f2 matrix (k x k)."""
    A = np.zeros((len(groups), T.shape[0]))
    for i, g in enumerate(groups): A[i, g] = 1.0 / len(g)
    C = A @ T @ A.T; d = np.diag(C); return d[:, None] + d[None, :] - 2 * C

def stats_from_f2(f):
    return [f[0, 1], f[2, 3], f[1, 2], f[0, 3], (f[0, 2] + f[0, 3] - f[2, 3]) / 2,
            (f[0, 3] + f[1, 3] - f[0, 1]) / 2, (f[0, 3] + f[1, 2] - f[0, 1] - f[2, 3]) / 2]

def groups_pop(labels):   # population design: pop1..pop4 = all individuals carrying that label
    lab = np.array([l.split("_")[0] for l in labels]); return [np.where(lab == f"pop{k}")[0] for k in (1, 2, 3, 4)]

def groups_ind(labels):   # individual design: pop{k}_1
    lab = list(labels); return [np.array([lab.index(f"pop{k}_1")]) for k in (1, 2, 3, 4)]

# ---------------------------------------------------------------- complete data
def complete_matrices(g):
    """returns C_ppca (SNP-centred covariance /S), G_hc (double-centred, het-corrected), C_cls (doubly centred, divisor S-1)."""
    S, M = g.shape; X = g / 2.0
    A = X.T @ X / S; h = (X * (1 - X)).mean(0)
    Gh = dcenter(A - np.diag(h))
    Xc = X - X.mean(1, keepdims=True); Cp = Xc.T @ Xc / S
    Xcc = Xc - Xc.mean(0, keepdims=True); Cc = Xcc.T @ Xcc / (S - 1)
    return Cp, Gh, Cc

# ---------------------------------------------------------------- missing data (pairwise-complete family)
def pairwise_inputs(g):
    O = g != 9; Of = O.astype(float); X0 = np.where(O, g / 2.0, 0.0); nobs = Of.sum(1)
    mus = np.divide(X0.sum(1), nobs, out=np.zeros(len(g)), where=nobs > 0); Xt = (X0 - mus[:, None]) * Of
    return O, Of, X0, mus, Xt

def pairwise_G(Xt, X0, Of, centred=True):
    N = Of.T @ Of; h = (X0 * (1 - X0) * Of).sum(0); o = Of.sum(0)
    A = (Xt if centred else X0).T @ (Xt if centred else X0)
    return dcenter(A / N - np.diag(h / o))

def observed_site_cov(Xt, Of):
    """observed-site-corrected covariance for PPCA / classical PCA (no heterozygosity correction)."""
    return dcenter(Xt.T @ Xt / (Of.T @ Of))

def mean_imputed_cov(Xt, M_snps):
    return dcenter(Xt.T @ Xt / M_snps)

def em_impute(Xc, miss, q, kind, iters, tol=1e-6, check_every=10, return_predictions=False, noise=None):
    """With return_predictions, also return the last reconstruction at every site.
    EM imputation (individuals x SNPs, SNP-centred on observed mean, missing = 0 start).
    kind 'pca': hard rank-q projection; 'ppca': shrinkage (lambda - s2)/lambda. Convergence: relative Frobenius change of
    imputed entries < tol (checked every `check_every` iterations) or `iters` iterations."""
    if iters < 1 or not 0 < q < Xc.shape[0]:
        raise ValueError("Invalid iteration count or rank")
    if kind == "hcpca":
        # Only observed entries carry genotype sampling noise. Predicted entries
        # are conditional means, so scale each diagonal by its observed fraction.
        if noise is None or np.shape(noise) != (Xc.shape[0],):
            raise ValueError("hcPCA needs one sampling variance per individual")
        D = dcenter(np.diag(noise * (~miss).mean(axis=1)))
    X = Xc.copy(); Mf = miss.astype(float); buf = np.empty_like(X); relF = np.inf; it = 0
    for it in range(1, iters + 1):
        G = X @ X.T / X.shape[1]
        if kind == "hcpca":
            l, V = eig_desc(dcenter(G) - D)
            # Best linear prediction from the retained PC scores: signal
            # covariance times the inverse of signal plus projected noise.
            r = min(q, np.count_nonzero(l > 1e-12))
            Vq = V[:, :r]
            signal = np.diag(l[:r])
            shrink = np.linalg.solve(signal + Vq.T @ D @ Vq, signal).T
            np.matmul(Vq @ shrink, Vq.T @ X, out=buf)
        else:
            l, V = eig_desc(G); Vq = V[:, :q]
            if kind == "ppca":
                s2 = l[q:].sum() / (len(l) - q); sh = np.maximum(l[:q] - s2, 0) / np.maximum(l[:q], 1e-12)
            elif kind == "pca":
                sh = np.ones(q)
            else:
                raise ValueError(kind)
            np.matmul(Vq, sh[:, None] * (Vq.T @ X), out=buf)
        if return_predictions and (it == iters or (tol > 0 and it % check_every == 0)):
            predictions = buf.copy()
        buf -= X; buf *= Mf; X += buf
        if it % check_every == 0 or it == iters:
            relF = np.sqrt(np.einsum("ij,ij->", buf, buf) / max(np.einsum("ij,ij,ij->", X, X, Mf), 1e-300))
            if relF < tol: break
    if return_predictions:
        # Return all entries from the last fitted model, including observed ones.
        return X, it, relF, predictions
    return X, it, relF

def drop_centering_mode(lam, U):
    """remove the centering eigenmode (eigenvector proportional to the ones vector, eigenvalue 0) of a double-centred matrix.
    For an indefinite matrix (hcPCA) this zero sorts between the positive and negative eigenvalues, so it must be removed
    explicitly; the M-1 remaining components then sum to the full matrix (the "all PCs" endpoint)."""
    k = int(np.argmax(np.abs(U.sum(0)))); return np.delete(lam, k), np.delete(U, k, axis=1)

def f2_signed_curve(lam, V, i, j, qs):
    cs = np.cumsum(lam * (V[i] - V[j]) ** 2); return [cs[q - 1] for q in qs]

def f2_ppca_curve(lam, V, i, j, qs):
    n = len(lam)
    return [np.sum((lam[:q] - (lam[q:].sum() / (n - q - 1) if q < n - 1 else 0.0)) * (V[i, :q] - V[j, :q]) ** 2) for q in qs]

# ---------------------------------------------------------------- population-level hcPCA
def pop_lse_G(X9, Mm):
    """X9: S x M genotypes (9 missing); Mm: M x P membership. Allele-frequency decomposition, diagonal corrected by p(1-p)/(n_hap-1)."""
    o = (X9 != 9); x = np.where(o, X9, 0).astype(float)
    pops = [np.where(Mm[:, j] > 0)[0] for j in range(Mm.shape[1])]
    cnt = np.stack([x[:, ix].sum(1) for ix in pops], 1); nh = np.stack([2 * o[:, ix].sum(1) for ix in pops], 1).astype(float)
    ok = nh >= 2; p = np.where(ok, cnt / np.maximum(nh, 1), 0.0)
    h = np.where(ok, p * (1 - p) / np.maximum(nh - 1, 1), 0.0); okf = ok.astype(float)
    return (p.T @ p) / (okf.T @ okf) - np.diag(h.sum(0) / okf.sum(0))

# ---------------------------------------------------------------- jackknife
def jk_manuscript(theta, cnt):
    """eq. bjk_var: V = 1/K sum_i (S-s_i)/s_i (theta_hat - theta_i)^2, theta_hat = mean of leave-one-block-out values."""
    theta = np.asarray(theta, float); S = cnt.sum(); K = len(cnt); th = theta.mean()
    return th, np.sqrt(((S - cnt) / cnt * (theta - th) ** 2).sum() / K)

def jk_vec(theta, cnt):
    theta = np.asarray(theta, float); S = cnt.sum(); K = len(cnt); th = theta.mean(0)
    return th, np.sqrt((((S - cnt) / cnt)[:, None] * (theta - th) ** 2).sum(0) / K)

def block_ranges(cnt):
    ends = np.cumsum(cnt); return ends - cnt, ends

def blocks_equal_snps(chrom, nb_total=50):
    """~nb_total contiguous blocks with equal SNP counts per chromosome (graph simulations)."""
    chrom = np.asarray(chrom); S = len(chrom); bid = np.empty(S, int); k = 0
    _, first = np.unique(chrom, return_index=True)
    for c in chrom[np.sort(first)]:
        ix = np.where(chrom == c)[0]; nb = max(1, int(round(nb_total * len(ix) / S)))
        for part in np.array_split(ix, nb): bid[part] = k; k += 1
    return bid, k

def seed_rng(seed): return np.random.default_rng(int(seed))
