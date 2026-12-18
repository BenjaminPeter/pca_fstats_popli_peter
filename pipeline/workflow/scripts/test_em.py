"""Small deterministic checks for the EM-style covariance estimators."""
import numpy as np
from numpy.testing import assert_allclose
from em_panel import corrected_cov, _sparse_cov
import pcalib as P


def test_panel():
    rng = np.random.default_rng(142)
    g = rng.binomial(2, 0.32, (250, 15))
    g[rng.random(g.shape) < 0.3] = 9
    O, F, _, _, X = P.pairwise_inputs(g)
    for q in (2, 9, 14):
        fit, it, _, pred = P.em_impute(X.T, ~O.T, q, "ppca", 8, tol=0, return_predictions=True)
        assert it == 8
        assert_allclose(fit.T[O], X[O])
        assert_allclose(pred.T[~O], fit.T[~O])
        direct = np.empty((15, 15))
        for i in range(15):
            for j in range(15):
                both = O[:, i] & O[:, j]
                p = pred[i] * pred[j]
                direct[i, j] = p.mean() + (X[:, i] * X[:, j] - p)[both].mean()
        out = corrected_cov(g, X.T @ X, F.T @ F, q, iters=8, chunk=41)
        assert_allclose(out, P.dcenter(direct), atol=1e-11)
        if q < 14:
            sparse = _sparse_cov(g, X.T @ X, F.T @ F, q, 8, 41)
            assert_allclose(sparse, out, atol=1e-11)
        assert_allclose(out.sum(1), 0, atol=1e-12)


def test_hcpca():
    rng = np.random.default_rng(173)
    g = rng.binomial(2, rng.uniform(0.1, 0.9, (600, 1)), (600, 20))
    for missing in (0, .3):
        g[rng.random(g.shape) < missing] = 9
        O, F, X0, _, X = P.pairwise_inputs(g)
        h = (X0 * (1-X0)).sum(0) / O.sum(0)
        filled, _, _, pred = P.em_impute(X.T, ~O.T, 9, "hcpca", 5,
                                           tol=0, return_predictions=True, noise=h)
        assert_allclose(filled.T[O], X[O])
        assert_allclose(pred.T[~O], filled.T[~O])
        H = np.eye(20) - 1/20
        D = H @ np.diag(h * O.mean(0)) @ H
        Z = X.T.copy()
        for _ in range(5):
            w, V = np.linalg.eigh(H @ (Z @ Z.T / len(X)) @ H - D)
            U = V[:, -9:][:, w[-9:] > 1e-12]
            signal = np.diag(w[-9:][w[-9:] > 1e-12])
            expected = U @ signal @ np.linalg.solve(U.T @ (Z @ Z.T / len(X)) @ U, U.T @ Z)
            Z = np.where(O.T, X.T, expected)
        assert_allclose(expected, pred, atol=1e-10)
        if missing == 0:
            C = pred @ pred.T / len(X) + (X.T @ X - pred @ pred.T) / (F.T @ F)
            assert_allclose(P.dcenter(C - np.diag(h)), P.pairwise_G(X, X0, F), atol=1e-12)


if __name__ == "__main__":
    test_panel()
    test_hcpca()
    print("EM checks passed")
