#!/usr/bin/env python3
"""Supplementary figure: classical MDS on 1 - f3 between the 1,928 individuals of the ancient Human Origins panel (AADR v66.p1).
Outgroup f3(Mbuti; i, j) for every pair of individuals i != j:
  f3(O; i, j) = mean over SNPs observed in O, i and j of [(p_O - x_i)(p_O - x_j) - p_O(1 - p_O)/(n_O - 1)],
with x the allele frequency of the individual (genotype/2; pseudo-haploid genotypes are 0 or 1), the bias correction for the outgroup
only (i != j, so the sampling errors of i and j are independent), and each pair on its own site set (pairwise complete).
Outgroup: Mbuti (HO array, assessment Pass). The dissimilarity is 1 - f3 (f3 <= 1 because allele frequencies lie in [0, 1]), with the
diagonal set to 0; classical MDS (Torgerson). Dimensions are oriented to correlate positively with the Fig 6 hcPCA panel (individuals).
usage: ancient_f3_mds.py AADR_DIR PANEL_DIR RES_DIR FIGDATA_DIR OUT_DIR"""
import sys, os, numpy as np, pandas as pd
aadr, pdir, res, fd, out = sys.argv[1:6]; os.makedirs(out, exist_ok=True)
# ---- ancient panel: groups and ploidy
ind = pd.read_csv(f"{pdir}/ancx_v66.ind", sep=r"\s+", header=None, names=["id", "sex", "pop"]); M = len(ind)
het = pd.read_csv(f"{res}/ancx_v66_het.csv"); assert (het.id.values == ind.id.values).all(); ploidy = het.ploidy.values
groups = list(dict.fromkeys(ind["pop"])); gi = np.array([groups.index(p) for p in ind["pop"]]); G = len(groups)
Z = np.zeros((M, G)); Z[np.arange(M), gi] = 1
snp_ids = [l.split()[0] for l in open(f"{pdir}/ancx_v66.snp")]; S = len(snp_ids)
# ---- outgroup genotypes from the packed AADR file, for the panel's SNPs
hind = [l.split() for l in open(f"{aadr}/HO.ind")]; N = len(hind)
an = pd.read_csv(f"{aadr}/HO.anno", sep="\t", dtype=str, low_memory=False, quoting=3); assess = an[an.columns[47]].values
orows = np.array([i for i, r in enumerate(hind) if r[2] == "Mbuti" and r[0].endswith(".HO") and assess[i] in ("Pass", "MERGE_PASS")])
hsnp = {l.split()[0]: i for i, l in enumerate(open(f"{aadr}/HO.snp"))}; sidx = np.array([hsnp[s] for s in snp_ids])
Sall = len(hsnp); rowlen = -(-Sall // 4)
Graw = np.memmap(f"{aadr}/v66.p1_HO.geno", dtype=np.uint8, mode="r", offset=48, shape=(N, rowlen))
codes = ((np.asarray(Graw[orows])[:, sidx // 4] >> (6 - 2 * (sidx % 4)).astype(np.uint8)) & 3)      # individuals x SNPs; 3 = missing
ob = codes != 3; cO = np.where(ob, codes, 0).sum(0).astype(float); nO = 2.0 * ob.sum(0)
okO = nO >= 2; pO = np.where(okO, cO / np.maximum(nO, 1), 0.0); hO = np.where(okO, pO * (1 - pO) / np.maximum(nO - 1, 1), 0.0)
print("outgroup Mbuti:", len(orows), "individuals; panel SNPs", S, "; observed in outgroup", int(okO.sum()), flush=True)
# ---- individual frequencies from the ASCII panel, accumulated in SNP chunks
raw = np.memmap(f"{pdir}/ancx_v66.geno", dtype=np.uint8, mode="r").reshape(S, M + 1)
num = np.zeros((M, M)); cnt = np.zeros((M, M)); cor = np.zeros((M, M))
for s in range(0, S, 20000):
    g = np.asarray(raw[s:s + 20000, :M]) - 48; obs = (g != 9) & okO[s:s + 20000, None]; x = np.where(obs, g, 0) / 2.0
    X = (pO[s:s + 20000, None] - x) * obs; m = obs.astype(float)
    num += X.T @ X; cnt += m.T @ m; cor += (m * hO[s:s + 20000, None]).T @ m
f3 = (num - cor) / np.maximum(cnt, 1)
off = ~np.eye(M, dtype=bool)
print("f3 range (i != j):", f3[off].min(), f3[off].max(), "; min pairwise SNPs", int(cnt[off].min()), "; median", int(np.median(cnt[off])), flush=True)
np.savez_compressed(f"{out}/ancx_ind_outgroup_f3_mbuti.npz", f3=f3.astype(np.float32), n_snps=cnt.astype(np.int32), ids=ind.id.values)
# ---- classical MDS on 1 - f3 (diagonal 0)
D = 1 - f3; np.fill_diagonal(D, 0.0); J = np.eye(M) - 1.0 / M; B = -0.5 * J @ (D ** 2) @ J
lam, V = np.linalg.eigh(B); o_ = np.argsort(lam)[::-1]; lam, V = lam[o_], V[:, o_]
K = 2; X = V[:, :K] * np.sqrt(np.maximum(lam[:K], 0)); pct = 100 * lam[:K] / lam[lam > 0].sum()
# ---- orientation and labels from the Fig 6 table (hcPCA, group heterozygosity; display signs already applied)
A = pd.read_csv(f"{fd}/anc_biplot_v66.csv"); A["ancient"] = A.ancient.astype(str).str.upper().eq("TRUE")
H = A[A.method == "hcPCA (group heterozygosity)"].set_index("id").loc[ind.id]
for k, c in ((0, "pc1"), (1, "pc2")):
    if np.corrcoef(X[:, k], H[c])[0, 1] < 0: X[:, k] *= -1
r1, r2 = np.corrcoef(X[:, 0], H.pc1)[0, 1], np.corrcoef(X[:, 1], H.pc2)[0, 1]
R = pd.DataFrame({"id": ind.id, "pop": ind["pop"], "dim1": X[:, 0], "dim2": X[:, 1], "ancient": H.ancient.values, "region": H.region.values, "era": H.era.values,
                  "pct1": pct[0], "pct2": pct[1], "r_dim1_hcpca_pc1": r1, "r_dim2_hcpca_pc2": r2})
R.to_csv(f"{out}/ancx_f3_mds.csv", index=False); print("ok; % of positive eigenvalues, dims 1-2:", np.round(pct, 2), "; r with hcPCA PC1, PC2:", round(r1, 3), round(r2, 3))
