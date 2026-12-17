#!/usr/bin/env python3
"""Group-based heterozygosity correction d_ii for individual-level hcPCA on a panel with pseudo-haploid individuals (ancient panel).
For individual i in group P at SNP s: p = allele frequency of P without i, n = alleles of P without i; d_is = p(1-p) n/(n-1) / n_i (n_i = alleles of i),
averaged over the SNPs observed in i with n >= 2 (Methods). Also writes the genotype-based term x(1-x) as d_pair, for comparison.
Checks tr C - tr G2 = (1 - 1/M) sum_i d_group (G2 = hcPCA matrix with the group correction, eigenvalues lh2 from ho_v66_analysis.py).
usage: group_diag.py PANEL_DIR PANEL RES_DIR OUT.csv   (ASCII EIGENSTRAT PANEL_DIR/PANEL.geno; RES_DIR/PANEL_het.csv, RES_DIR/PANEL_eig.npz)"""
import sys, numpy as np, pandas as pd
pdir, panel, res, out = sys.argv[1:5]
ind = pd.read_csv(f"{pdir}/{panel}.ind", sep=r"\s+", header=None, names=["id", "sex", "pop"])
M = len(ind); raw = np.fromfile(f"{pdir}/{panel}.geno", dtype=np.uint8); S = raw.size // (M + 1)
g = raw.reshape(S, M + 1)[:, :M] - 48; del raw
het = pd.read_csv(f"{res}/{panel}_het.csv"); assert (het.id.values == ind.id.values).all()
ploidy = het.ploidy.values
order = sorted(ind["pop"].unique()); ix = np.array([order.index(p) for p in ind["pop"]]); Z = np.zeros((M, len(order))); Z[np.arange(M), ix] = 1
hpi = np.zeros(M); opi = np.zeros(M); h = np.zeros(M); o = np.zeros(M)
for s in range(0, S, 3000):
    gb = g[s:s + 3000]; Ob = gb != 9; Of = Ob.astype(float); gv = np.where(Ob, gb, 0).astype(float); X0 = gv / 2
    h += (X0 * (1 - X0) * Of).sum(0); o += Of.sum(0)
    npop = (Of * ploidy) @ Z; cpop = (gv * (ploidy / 2)) @ Z
    nl = npop[:, ix] - ploidy * Of; cl = cpop[:, ix] - X0 * ploidy * Of
    use = (nl >= 2) & Ob; pl = np.divide(cl, np.maximum(nl, 1)); fac = np.where(nl > 1, nl / np.maximum(nl - 1, 1), 0.)
    hpi += (pl * (1 - pl) * fac / ploidy * use).sum(0); opi += use.sum(0)
d_group = hpi / np.maximum(opi, 1); d_pair = h / o
pd.DataFrame({"id": ind.id, "ploidy": ploidy, "d_pair": d_pair, "d_group": d_group}).to_csv(out, index=False)
e = np.load(f"{res}/{panel}_eig.npz"); c = 1 - 1 / M
lhs, rhs = float(e["trC"]) - e["lh2"].sum(), c * d_group.sum()
print(panel, S, "SNPs", M, "individuals; trC - trG2 =", lhs, "; (1-1/M) sum d_group =", rhs)
assert abs(lhs - rhs) < 1e-6 * float(e["trC"]), "group correction does not match the hcPCA matrix"
