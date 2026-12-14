"""Stage estimate: complete-data estimators for one 10-population replicate.
Methods: classical PCA, PPCA (divisor M-q-1), hcPCA (top-q or all PCs, signed or |eigenvalue| order; centering eigenmode removed); designs: population-based / individual-based.
Outputs (per-site scale):
  <out>/complete_stats.csv       Table S1 statistics at q = Q (hcPCA also with all PCs)
  <out>/complete_f2curve.csv     F2(X1,X4) against number of PCs (Fig 3 A-B) + uncorrected reference (classical, all PCs)
  <out>/complete_divergence.csv  F2(X1,X2), F3(X2;X1,X3), F3(X10;X1,X2) at q = Q (Fig 2D shallow-divergence panel)
  <out>/meta.csv                 n_snps, n_ind, truth per site (= extensive truth / n_snps)
  --fig1 / --fig2: single-replicate panel data
usage: est_complete.py PREFIX TRUEDIR OUTDIR Q QLIST(comma) [--mul MU*L] [--fig1] [--fig2]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
prefix, truedir, out, Q, qlist = sys.argv[1:6]; Q = int(Q); qs = [int(x) for x in qlist.split(",")]
os.makedirs(out, exist_ok=True)
MUL = float(sys.argv[sys.argv.index("--mul") + 1]) if "--mul" in sys.argv else 1.0   # mutation_rate x sequence length: truth (branch f2 per bp) x MUL / n_snps = truth per SNP
g, lab, pos = P.read_eigenstrat(prefix); S, M = g.shape
Cp, Gh, Cc = P.complete_matrices(g)
lp, Up = P.eig_desc(Cp); lh, Uh = P.eig_desc(Gh); lc, Uc = P.eig_desc(Cc)
designs = {"Population-based": P.groups_pop(lab), "Individual-based": P.groups_ind(lab)}
Ts = {"PPCA": P.ppca_T(Cp, Q), "hcPCA": P.lse_T(Gh, Q), "hcPCA (all PCs)": Gh, "classical PCA": P.classical_T(Cc, Q)}
rows = []
for d, grp in designs.items():
    for m, T in Ts.items():
        for st, v in zip(P.STATS, P.stats_from_f2(P.f2_from_T(T, grp))):
            rows.append(dict(design=d, method=m, q=(M if "all" in m else Q), statistic=st, value=v))
pd.DataFrame(rows).to_csv(f"{out}/complete_stats.csv", index=False)
qs = sorted({q for q in qs if q < M - 1} | {M - 1}); curve = []   # "all PCs" = M-1 non-null components
curve = []
for d, grp in designs.items():
    A = np.zeros((4, M))
    for i, gi in enumerate(grp): A[i, gi] = 1.0 / len(gi)
    lh0, Uh0 = P.drop_centering_mode(lh, Uh)        # hcPCA: M-1 non-null components, so q = M-1 is the full matrix in either order
    oa = np.argsort(-np.abs(lh0), kind="stable")   # hcPCA components ordered by absolute eigenvalue
    for meth, lam, U in (("classical PCA", lc, Uc), ("hcPCA", lh0, Uh0), ("hcPCA (|eigenvalue| order)", lh0[oa], Uh0[:, oa]), ("PPCA", lp, Up)):
        Z = (U.T @ A.T).T
        vals = P.f2_ppca_curve(lam, Z, 0, 3, qs) if meth == "PPCA" else P.f2_signed_curve(lam, Z, 0, 3, qs)
        for q, v in zip(qs, vals): curve.append(dict(design=d, method=meth, q=q, f2_X1X4=v))
    Z = (Uc.T @ A.T).T; curve.append(dict(design=d, method="uncorrected (all PCs)", q=M - 1, f2_X1X4=float(np.sum(lc * (Z[0] - Z[3]) ** 2))))
pd.DataFrame(curve).to_csv(f"{out}/complete_f2curve.csv", index=False)
def grp10(d):   # groups (X10, X1, X2) for F3(X10; X1, X2) in the given design
    if d.startswith("Population"): return [np.where(np.array([l.split("_")[0] for l in lab]) == f"pop{k}")[0] for k in (10, 1, 2)]
    return [np.array([lab.index(f"pop{k}_1")]) for k in (10, 1, 2)]
div = []
for d, grp in designs.items():
    for m in ("classical PCA", "hcPCA", "PPCA"):
        f = P.f2_from_T(Ts[m], grp); fx = P.f2_from_T(Ts[m], grp10(d))   # fx: order X10, X1, X2
        div.append(dict(design=d, method=m, q=Q, f2=f[0, 1], f3=(f[1, 0] + f[1, 2] - f[0, 2]) / 2, f3x=(fx[0, 1] + fx[0, 2] - fx[1, 2]) / 2))
pd.DataFrame(div).to_csv(f"{out}/complete_divergence.csv", index=False)
tv = MUL * np.loadtxt(f"{truedir}/true_fstats.csv", delimiter=","); tm = MUL * np.loadtxt(f"{truedir}/true_f2mat", delimiter=",")
meta = dict(n_snps=S, n_ind=M, true_f2_X1X2=tv[0] / S, true_f3_X2_X1X3=tv[1] / S, true_f4=tv[2] / S, true_f3_X10_X1X2=(tv[3] / S if len(tv) > 3 else float('nan')))
meta.update({f"true_{s}": v / S for s, v in zip(P.STATS, P.stats_from_f2(tm))})
pd.DataFrame([meta]).to_csv(f"{out}/meta.csv", index=False)
if "--fig1" in sys.argv:
    sel = [i for k in (1, 2, 3, 4) for i in [j for j, l in enumerate(lab) if l.startswith(f"pop{k}_")][:3]]
    L = []
    for name, T in (("Classical PCA", Cp), ("PPCA", P.ppca_T(Cp, Q)), ("hcPCA", Gh)):
        Tm = T[np.ix_(sel, sel)]
        L += [dict(method=name, i=a + 1, j=b + 1, cov=Tm[a, b]) for a in range(12) for b in range(12)]
    pd.DataFrame(L).to_csv(f"{out}/fig1_cov_4pop.csv", index=False)
    psi = P.ppca_psi(lp, Q)
    pd.DataFrame(dict(PC=np.arange(1, M + 1), classical=lp, ppca=lp - psi, hcpca=lh, psi=psi, q=Q)).to_csv(f"{out}/fig1_eigenvalues_common_scale.csv", index=False)
if "--fig2" in sys.argv:
    psi = P.ppca_psi(lp, Q); W = Up[:, :Q] * np.sqrt(lp[:Q] - psi)
    ss = (W ** 2).sum(0); pct = 100 * ss / ss.sum()
    pd.DataFrame(dict(PC=np.arange(1, Q + 1), sum_sq=ss, pct_retained=pct, sigma=psi)).to_csv(f"{out}/fig2_ppca_pct.csv", index=False)
    lbl = [f"PC{k+1} ({pct[k]:.1f}%)" for k in range(Q)]
    pd.DataFrame([dict(ind=lab[i], pop="X" + lab[i].split("_")[0][3:], PC=k + 1, label=lbl[k], value=W[i, k]) for k in range(Q) for i in range(M)]).to_csv(f"{out}/fig2_ppca_pcs_long.csv", index=False)
    Tq = P.ppca_T(Cp, Q); ind = lambda k: np.array([i for i, l in enumerate(lab) if l.split("_")[0] == f"pop{k}"])  # population design
    f = P.f2_from_T(Tq, [ind(10), ind(1), ind(2), ind(9), ind(4)])          # order: X10, X1, X2, X9, X4
    f3a = (f[0, 1] + f[0, 2] - f[1, 2]) / 2; f3b = (f[3, 1] + f[3, 4] - f[1, 4]) / 2
    pd.DataFrame([dict(statistic=s, value=v, q=Q, method="PPCA", noise_divisor="M-q-1", n_snps=S, n_ind=M)
                  for s, v in (("f3(X10;X1,X2)", f3a), ("f3(X9;X1,X4)", f3b), ("f2(X1,X4)", f[1, 4]))]).to_csv(f"{out}/fig2_fstats.csv", index=False)
if "--fig2" in sys.argv:   # Fig 2 B/C: coordinates on the first Q PCs for classical PCA, PPCA, hcPCA (signs aligned to PPCA)
    Wp = Up[:, :Q] * np.sqrt(lp[:Q] - psi)
    Wc = Up[:, :Q] * np.sqrt(lp[:Q]); Wh = Uh[:, :Q] * np.sqrt(lh[:Q])
    for k in range(Q):
        for Wx, Ux in ((Wc, Up), (Wh, Uh)):
            if np.dot(Wx[:, k], Wp[:, k]) < 0: Wx[:, k] *= -1
    pct = {"Classical PCA": 100 * lp[:Q] / lp.sum(), "PPCA": 100 * (lp[:Q] - psi) / (lp[:Q] - psi).sum(), "hcPCA": 100 * lh[:Q] / lh[:Q].sum()}
    rows = [dict(method=m, ind=lab[i], pop="X" + lab[i].split("_")[0][3:], PC=k + 1, pct=pct[m][k], value=Wx[i, k])
            for m, Wx in (("Classical PCA", Wc), ("PPCA", Wp), ("hcPCA", Wh)) for k in range(Q) for i in range(M)]
    pd.DataFrame(rows).to_csv(f"{out}/fig2_pcs_all_methods.csv", index=False)
    # variance explained as in the Human Origins figures (Theory, eq. fst_eig): contribution of PC k to F_ST = structure variance / (V_B + V_W)
    # hcPCA: V_B = tr(G) (all PCs), V_W = c sum_i n_i d_ii = 2 (tr(C) - tr(G)) for diploid individuals (tr C - tr G = c sum_i d_ii);
    # PPCA (q PCs): V_B = sum_{k<=q} (lambda_k - psi), V_W = c psi sum_i n_i = 2 (M - 1) psi; classical PCA: % of the total variance
    trC = float(lp.sum()); trG = float(lh.sum()); Th = trG + 2 * (trC - trG); VBp = float((lp[:Q] - psi).sum()); Tp = VBp + 2 * (M - 1) * psi
    Hbar = float("nan")
    fstc = {"Classical PCA": 100 * lp[:Q] / lp.sum(), "PPCA": 100 * (lp[:Q] - psi) / Tp, "hcPCA": 100 * lh[:Q] / Th}
    fstq = {"Classical PCA": np.nan, "PPCA": VBp / Tp, "hcPCA": trG / Th}          # F_ST in the subtitles: PPCA over q PCs, hcPCA over all PCs
    fsta = {"Classical PCA": 1.0, "PPCA": np.nan, "hcPCA": trG / Th}
    pd.DataFrame([dict(method=m, PC=k + 1, pct=pct[m][k], eigenvalue=ev, fst_contrib_pct=fstc[m][k], fst_q=fstq[m], fst_all=fsta[m], Hbar=Hbar, q=Q)
                  for m, evs in (("Classical PCA", lp), ("PPCA", lp - psi), ("hcPCA", lh)) for k, ev in enumerate(evs[:Q])]).to_csv(f"{out}/fig2_pct_all_methods.csv", index=False)
print("ok", out, S, M)
