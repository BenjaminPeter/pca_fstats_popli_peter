#!/usr/bin/env python3
"""Make the present-day individuals of a panel pseudo-haploid (robustness check, Supplementary figure on pseudo-haploid present-day data).
Each heterozygous call of a present-day individual (date 0 in PANEL.panel_table.csv) becomes 0 or 2 with probability 1/2, i.e. one allele drawn
at random, as for pseudo-haploid ancient data; homozygous and missing calls are unchanged. Ancient individuals are copied unchanged.
The SNP set is kept (no re-filtering), so the panel differs from the input only in the present-day genotypes.
Draws are per individual and per SNP of the full HO release (random stream seeded by SEED and the individual ID, indexed by the SNP's position in
HO.snp), so a present-day individual gets the same allele at a SNP in every panel built with the same SEED.
usage: pseudohaploidize_panel.py PANELDIR IN_PANEL OUT_PANEL HO.snp SEED"""
import sys, zlib, shutil, numpy as np, pandas as pd
pdir, pin, pout, hosnp, seed = sys.argv[1:6]; seed = int(seed)
ind = pd.read_csv(f"{pdir}/{pin}.ind", sep=r"\s+", header=None, names=["id", "sex", "pop"]); M = len(ind)
tab = pd.read_csv(f"{pdir}/{pin}.panel_table.csv"); assert list(tab.gid) == list(ind.id)
modern = (tab.bp.fillna(0) == 0).to_numpy()
ho_ids = [l.split()[0] for l in open(hosnp)]; ho_ix = {s: i for i, s in enumerate(ho_ids)}
snp_ids = [l.split()[0] for l in open(f"{pdir}/{pin}.snp")]; six = np.array([ho_ix[s] for s in snp_ids]); S = len(six)
raw = np.fromfile(f"{pdir}/{pin}.geno", dtype=np.uint8).reshape(S, M + 1)
nhet0 = 0; nhet_anc = int((raw[:, :M][:, ~modern] == 49).sum())
for j in np.where(modern)[0]:
    rng = np.random.default_rng([seed, zlib.crc32(ind.id[j].encode())])
    pick = rng.random(len(ho_ids))[six] < 0.5                      # True: keep the derived (counted) allele -> 2, else 0
    col = raw[:, j]; het = col == 49; nhet0 += int(het.sum())
    col[het] = np.where(pick[het], 50, 48); raw[:, j] = col
assert not (raw[:, :M][:, modern] == 49).any()
raw.tofile(f"{pdir}/{pout}.geno")
shutil.copy(f"{pdir}/{pin}.snp", f"{pdir}/{pout}.snp"); shutil.copy(f"{pdir}/{pin}.ind", f"{pdir}/{pout}.ind")
tab.to_csv(f"{pdir}/{pout}.panel_table.csv", index=False)
print(f"{pout}: {M} individuals ({int(modern.sum())} present-day made pseudo-haploid; {nhet0} heterozygous calls resolved), {S} SNPs; "
      f"heterozygous calls left in ancient individuals: {nhet_anc}")
