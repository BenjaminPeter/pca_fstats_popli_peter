"""Memory-bounded version of the Fig. S2 estimator for SNP-major genotype panels."""
import numpy as np
from pcalib import dcenter, eig_desc


def corrected_cov(g, A, N, q, iters=30, chunk=4096):
    """Observed-centered products A and joint counts N come from the panel pass.
    Store only the scores of the last predictions so no full imputed matrix is needed.
    """
    S, M = g.shape
    if not 0 < q < M or iters < 1 or np.any(N == 0):
        raise ValueError("Invalid rank, iteration count or missing overlap")
    # At M-1 PCs the EM reconstructs the data exactly, so the predictions carry no
    # information; use the observed-site-corrected (pairwise) covariance instead.
    if q == M - 1:
        return dcenter(A / N)
    # In the low-missingness panels the changes are sparse. Reuse the
    # observed product matrix instead of recomputing all observed products.
    if np.mean(np.diag(N)) > .98 * S:
        return _sparse_cov(g, A, N, q, iters, chunk)
    scores = np.empty((S, q))
    gram = A
    last = None
    for it in range(iters):
        lam, U = eig_desc(gram / S)
        V = U[:, :q]
        psi = lam[q:].sum() / (len(lam) - q - 1)   # divisor M-q-1: one eigenvalue is 0 from centring
        weights = np.maximum(lam[:q] - psi, 0) / np.maximum(lam[:q], 1e-12)
        gram = np.zeros_like(A)
        for i in range(0, S, chunk):
            block = g[i:i+chunk]
            observed = block != 9
            X = np.where(observed, block, 0).astype(float)
            X *= 0.5
            X -= (X.sum(1) / observed.sum(1).clip(min=1))[:, None]
            rows = scores[i:i+chunk]
            if last is None:
                X *= observed
            else:
                np.copyto(X, rows @ last.T, where=~observed)
            rows[:] = (X @ V) * weights
            pred = rows @ V.T
            if it + 1 == iters:
                pred *= observed
                gram += pred.T @ pred
            else:
                np.copyto(X, pred, where=~observed)
                gram += X.T @ X
        last = V
        if (it+1) % 5 == 0:
            print("EM rank", q, "iteration", it+1, flush=True)
    # gram now sums predicted products over jointly observed sites only.
    return dcenter(V @ (scores.T @ scores / S) @ V.T + (A - gram) / N)

def _sparse_cov(g, A, N, q, iters, chunk):
    """Algebraically identical update for panels with few missing entries."""
    from scipy.sparse import csr_matrix
    S, M = g.shape
    # X is zero-filled observed data, R predicts only the missing entries.
    # (X+R)'(X+R) = A + B + B' with B = R'(X+R/2).
    prior = [None] * ((S + chunk - 1) // chunk)
    gram = A
    for it in range(iters):
        lam, U = eig_desc(gram / S)
        V = U[:, :q]
        weights = np.maximum(lam[:q] - lam[q:].sum() / (len(lam) - q - 1), 0) / np.maximum(lam[:q], 1e-12)
        B = np.zeros_like(A)
        for k, i in enumerate(range(0, S, chunk)):
            block = g[i:i+chunk]
            a, b = np.where(block == 9)
            X = block * .5
            X[a, b] = 0
            count = M - np.bincount(a, minlength=len(block))
            X -= (X.sum(1) / count.clip(min=1))[:, None]
            X[a, b] = 0 if prior[k] is None else prior[k]
            scores = (X @ V) * weights
            if it + 1 == iters:
                pred = scores @ V.T
                pred[a, b] = 0
                B += pred.T @ pred
                if k == 0:
                    score_gram = np.zeros((q, q))
                score_gram += scores.T @ scores
            else:
                y = np.einsum("ij,ij->i", scores[a], V[b])
                prior[k] = y
                X[a, b] = y * .5
                B += csr_matrix((y, (b, a)), shape=(M, len(block))) @ X
        gram = A + B + B.T
        if (it+1) % 5 == 0:
            print("EM rank", q, "iteration", it+1, flush=True)
    return dcenter(V @ (score_gram / S) @ V.T + (A - B) / N)
