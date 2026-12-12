#!/usr/bin/env python3
"""Individual- and population-level PCA estimators on one v66.p1 panel (ASCII EIGENSTRAT in PANELDIR).
usage: ho_v66_analysis.py PANELDIR PANEL OUTPREFIX
Ploidy is inferred per individual: an individual with no heterozygous call is pseudo-haploid (one allele per SNP, genotype 0/2), otherwise diploid.
Individual level (pairwise observed-site estimators, as obs_lib):  X = genotype/2, SNP-centred on the observed mean, A = X^T X, N = jointly observed SNPs,
   hcPCA G = dcenter(A/N - diag(h/o)), h = mean x(1-x) (zero for pseudo-haploid individuals: the correction is unavailable),  PPCA C = dcenter(A/N), divisor M-q-1.
Population level: p = derived alleles / observed alleles (diploid 2, pseudo-haploid 1 allele per individual); only sites with n >= 2 observed alleles in the group are used (pairwise complete), h = p(1-p)/(n-1); G_pop = dcenter(A/N - diag(h/o)).
Outputs: _pcs.csv (individual PCs: hcPCA and PPCA, 10 each), _eig.npz, _het.csv (ploidy), _popF2.csv (all population pairs: individual hcPCA/PPCA and population hcPCA/PPCA at several q)."""
import sys, numpy as np, pandas as pd
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ho_lib
from ho_lib import dcenter, eig_desc, lse_T, ppca_T, edge_q
pdir, panel, outp = sys.argv[1:4]; ho_lib.R = pdir
g, ind, snp = ho_lib.read_panel(panel); S, M = g.shape; print(panel, "M", M, "S", S, flush=True)
nhet = (g == 1).sum(0); haploid = nhet == 0; print("pseudo-haploid individuals:", int(haploid.sum()), "of", M, flush=True)
ploidy = np.where(haploid, 1.0, 2.0)
order = sorted(ind["pop"].unique()); P = len(order); ix = np.array([order.index(p) for p in ind["pop"]]); Z = np.zeros((M, P)); Z[np.arange(M), ix] = 1
A = np.zeros((M, M)); N = np.zeros((M, M)); h = np.zeros(M); o = np.zeros(M); hpi = np.zeros(M); opi = np.zeros(M)
Ap = np.zeros((P, P)); NNp = np.zeros((P, P)); hp = np.zeros(P); op = np.zeros(P)
CH = 3000 if M > 1500 else 8000
for s in range(0, S, CH):
    gb = g[s:s + CH]; Ob = gb != 9; Of = Ob.astype(np.float64); gv = np.where(Ob, gb, 0).astype(np.float64); X0 = gv / 2.0
    nobs = Of.sum(1); mus = np.divide(X0.sum(1), nobs, out=np.zeros(len(gb)), where=nobs > 0); Xt = (X0 - mus[:, None]) * Of
    A += Xt.T @ Xt; N += Of.T @ Of; h += (X0 * (1 - X0) * Of).sum(0); o += Of.sum(0)
    npop = (Of * ploidy[None, :]) @ Z; cpop = (gv * (ploidy[None, :] / 2.0)) @ Z          # alleles and derived alleles per group
    nl = npop[:, ix] - ploidy[None, :] * Of; cl = cpop[:, ix] - X0 * ploidy[None, :] * Of  # leave-one-out group counts for each individual
    use = (nl >= 2) & Ob; pl = np.divide(cl, np.maximum(nl, 1), out=np.zeros_like(cl)); fac = np.where(nl > 1, nl / np.maximum(nl - 1, 1), 0.0)
    hpi += (pl * (1 - pl) * fac / ploidy[None, :] * use).sum(0); opi += use.sum(0)        # unbiased p(1-p)/ploidy from the group frequency
    n = (Of * ploidy[None, :]) @ Z; cnt = (gv * (ploidy[None, :] / 2.0)) @ Z; ok = n >= 2; okf = ok.astype(float)   # pairwise complete: a group needs >= 2 observed alleles, so that p(1-p)/(n-1) is defined
    p = np.where(ok, cnt / np.maximum(n, 1), 0.0); hh = np.where(n >= 2, p * (1 - p) / np.maximum(n - 1, 1), 0.0) * okf
    mp = (p * okf).sum(1) / okf.sum(1); pc = (p - mp[:, None]) * okf
    Ap += pc.T @ pc; NNp += okf.T @ okf; hp += hh.sum(0); op += okf.sum(0)
    if (s // CH) % 10 == 0: print("  chunk", s // CH, flush=True)
G = dcenter(A / N - np.diag(h / o)); C = dcenter(A / N)
G2 = dcenter(A / N - np.diag(hpi / np.maximum(opi, 1)))   # individual-level hcPCA with the heterozygosity taken from the group frequency, scaled to each individual's ploidy
lh2, Uh2 = eig_desc(G2); qe2 = int((lh2 > abs(lh2.min())).sum()); print("individual hcPCA (group heterozygosity) edge q", qe2, flush=True)
lh, Uh = eig_desc(G); lp, Up = eig_desc(C); qe = int((lh > abs(lh.min())).sum()); print("individual hcPCA edge q", qe, "min eig", lh.min(), flush=True)
Gp = dcenter(Ap / NNp - np.diag(hp / op)); Cpp = dcenter(Ap / NNp); lgp, Ugp = eig_desc(Gp); qep = int((lgp > abs(lgp.min())).sum()); print("pop hcPCA edge q", qep, flush=True)
# individual-level PCs
psi10 = lp[10:].sum() / (M - 10 - 1)
pcs = pd.DataFrame({"id": ind["id"], "pop": ind["pop"], "ploidy": ploidy})
for k in range(10): pcs[f"hc{k+1}"] = Uh[:, k] * np.sqrt(np.maximum(lh[k], 0)); pcs[f"hg{k+1}"] = Uh2[:, k] * np.sqrt(np.maximum(lh2[k], 0)); pcs[f"pp{k+1}"] = Up[:, k] * np.sqrt(np.maximum(lp[k] - psi10, 0))
pcs.to_csv(outp + "_pcs.csv", index=False); pd.DataFrame({"id": ind["id"], "pop": ind["pop"], "n_obs": o, "n_het": nhet, "ploidy": ploidy}).to_csv(outp + "_het.csv", index=False)
np.savez(outp + "_eig.npz", lh=lh, lh2=lh2, qe2=qe2, lp=lp, lgp=lgp, psi10=psi10, qe=qe, qep=qep)
if M <= 1500: np.savez_compressed(outp + "_eigvec.npz", Up=Up.astype(np.float32), lp=lp, Uh=Uh.astype(np.float32), lh=lh, ids=np.array(ind["id"]), pops=np.array(ind["pop"]))   # for q-sweeps
# population F2 from individual-level T (within-population distinct-pair means), vectorised
cntp = Z.sum(0); tr = np.array([0.0] * P)
def popF2_from(lam, U, q, sig=0.0):
    """T = U_q diag(lam_q - sig) U_q^T"""
    w = lam[:q] - sig; ZU = Z.T @ U[:, :q]; Sab = (ZU * w) @ ZU.T
    d = (U[:, :q] ** 2 * w).sum(1); trp = Z.T @ d
    within = np.where(cntp >= 2, (np.diag(Sab) - trp) / np.maximum(cntp * (cntp - 1), 1), trp)       # n = 1: T_ii
    cross = Sab / np.outer(cntp, cntp); return within[:, None] + within[None, :] - 2 * cross
def popF2_pop(T): d = np.diag(T); return d[:, None] + d[None, :] - 2 * T
iu = np.triu_indices(P, 1); out = pd.DataFrame({"pop1": [order[i] for i in iu[0]], "pop2": [order[j] for j in iu[1]]})
qlist = sorted({2, 10, 30, qe} | ({100} if M > 200 else set()))
for q in qlist: out[f"hcind_{q}"] = popF2_from(lh, Uh, q)[iu]; out[f"ppind_{q}"] = popF2_from(lp, Up, q, lp[q:].sum() / (M - q - 1))[iu]
for q in qlist: out[f"hcgind_{q}"] = popF2_from(lh2, Uh2, q)[iu]
out["hcgind_all"] = popF2_from(lh2, Uh2, M)[iu]; out["hcind_all"] = popF2_from(lh, Uh, M)[iu]; out["ppind_all"] = popF2_from(lp, Up, M - 1)[iu]
for q in sorted({2, 10, 30, qep}):
    if q < P: out[f"hcpop_{q}"] = popF2_pop(lse_T(Gp, q))[iu]; out[f"pppop_{q}"] = popF2_pop(ppca_T(Cpp, q))[iu]
out["hcpop_all"] = popF2_pop(Gp)[iu]; out["pppop_all"] = popF2_pop(Cpp)[iu]; out["qedge_ind"] = qe; out["qedge_pop"] = qep
out.to_csv(outp + "_popF2.csv", index=False)
kk = min(10, P); pd.DataFrame({"pop": order, **{f"PC{k+1}": Ugp[:, k] * np.sqrt(max(lgp[k], 0)) for k in range(kk)}}).to_csv(outp + "_pop_hcpca_pcs.csv", index=False)   # population-level hcPCA coordinates
print("done", panel, flush=True)
