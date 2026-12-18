#!/usr/bin/env python3
"""Rebuild the Human Origins analysis panels from AADR v66.p1 (HO release: 584,131 SNPs, 27,594 rows; packed EIGENSTRAT).
usage: build_panels_v66.py AADR_DIR LISTS_DIR OUT_DIR   (AADR_DIR holds HO.ind, HO.anno, HO.snp, v66.p1_HO.geno; LISTS_DIR = resources/aadr)
Panels (one row per individual; ASCII EIGENSTRAT restricted to autosomal SNPs polymorphic in the panel):
  we_v66        present-day West Eurasia: HO-array (.HO) individuals whose Group ID is one of the 61 populations of westeurasian1.poplist present in v66
  world_v66     present-day worldwide panel: Group IDs of the old worldfoci2 panel, renamed where AADR renamed them
  ancx_v66      we_v66 + expanded ancient West Eurasian panel (dated, ASSESSMENT Pass/MERGE_PASS, >=30,000 HO SNPs, lat 30-72, lon -12..70,
                groups with >=20 such individuals and median date >3,000 BP, flagged labels removed, <=15 individuals per group)
Per-individual row choice: pseudo-haploid rows (AG/TW/SG/...) preferred over diploid shotgun (.DG); then most SNPs on HO."""
import sys, os, numpy as np, pandas as pd
AADR, D, OUT = (os.path.abspath(x) for x in sys.argv[1:4]); D += "/"; os.makedirs(OUT, exist_ok=True); os.chdir(AADR)
rd = lambda f: [l.split() for l in open(f)]
ind = pd.DataFrame(rd("HO.ind"), columns=["gid", "sex", "pop"]); N = len(ind)
an = pd.read_csv("HO.anno", sep="\t", dtype=str, low_memory=False, quoting=3); c = an.columns
an = an.rename(columns={c[0]: "gid", c[2]: "iid", c[16]: "country", c[17]: "lat", c[18]: "lon", c[10]: "bp", c[47]: "assess", c[27]: "snps_ho"})[["gid", "iid", "country", "lat", "lon", "bp", "assess", "snps_ho"]]
assert (an.gid.values == ind.gid.values).all(); an["pop"] = ind["pop"].values; an["row"] = np.arange(N); an["sex"] = ind["sex"].values
for k in ("lat", "lon", "bp", "snps_ho"): an[k] = pd.to_numeric(an[k], errors="coerce")
an["bp"] = an.bp.fillna(0); an["suf"] = an.gid.str.extract(r"\.([A-Z]{2,3})$")[0].fillna("none")
an["diploid"] = an.suf == "DG"
def one_per_individual(d):
    d = d.assign(pref=(~d.diploid).astype(int)).sort_values(["iid", "pref", "snps_ho"], ascending=[True, False, False])
    return d.drop_duplicates("iid")
ok = ["Pass", "MERGE_PASS"]
# ---- present-day West Eurasia
we = [l.strip() for l in open(D + "westeurasian1.poplist") if l.strip()]
M1 = an[(an.bp == 0) & an["pop"].isin(we) & (an.suf == "HO") & an.assess.isin(ok)]; M1 = one_per_individual(M1)
print("we_v66:", len(M1), "inds,", M1["pop"].nunique(), "pops; absent labels:", [p for p in we if p not in set(M1["pop"])])
# ---- worldwide (old panel populations; renamed labels)
old_w = sorted({r[2] for r in rd(D + "worldfoci2.ind")}); ren = {"AA": "AfricanAmericans", "Esan": "ESN", "Yoruba": "YRI"}
wl = [ren.get(p, p) for p in old_w]
M2 = an[(an.bp == 0) & an["pop"].isin(wl) & (an.suf == "HO") & an.assess.isin(ok)]; M2 = one_per_individual(M2)
print("world_v66:", len(M2), "inds,", M2["pop"].nunique(), "of", len(old_w), "pops; absent:", [p for p in wl if p not in set(M2["pop"])])
# ---- expanded ancient West Eurasia
q = an[(an.bp > 0) & an.assess.isin(ok) & (an.snps_ho >= 30000) & an.lat.between(30, 72) & an.lon.between(-12, 70)]
q = q[~q["pop"].str.contains(r"-o\b|Dup|Ignore|_o$|Related|related|contam|outlier|Georgia_Kotias|Georgia_Satsurblia", case=False, regex=True)]
q = one_per_individual(q); cnt = q["pop"].value_counts(); med = q.groupby("pop").bp.median()
keep_pops = cnt.index[(cnt >= 20) & (med.reindex(cnt.index) > 3000)]   # medium panel: >=20 qualifying individuals, median date older than 3,000 BP
q = q[q["pop"].isin(keep_pops)]
rng = np.random.default_rng(20261125)
AX = pd.concat([g.sample(min(len(g), 15), random_state=int(rng.integers(1 << 30))) for _, g in q.groupby("pop")])
print("ancx ancient:", len(AX), "inds,", AX["pop"].nunique(), "groups; diploid rows:", int(AX.diploid.sum()), "median BP:", AX.bp.median())
# ---- summaries for review
os.makedirs(OUT, exist_ok=True)
for nm, d in (("we", M1), ("world", M2)): d.groupby("pop").size().rename("n").to_csv(f"{OUT}/summary_{nm}.csv")
AX.groupby("pop").agg(n=("iid", "size"), median_bp=("bp", "median"), country=("country", lambda x: x.mode().iat[0] if len(x.mode()) else ""), snps_ho=("snps_ho", "median"), lat=("lat", "median"), lon=("lon", "median")).to_csv(f"{OUT}/summary_ancx.csv")
if os.environ.get("DRY"): sys.exit(0)
# ---- write panels
snp = [l.rstrip("\n") for l in open("HO.snp")]; S = len(snp); chrom = np.array([int(l.split()[1]) if l.split()[1].isdigit() else 0 for l in snp])
auto = np.where((chrom >= 1) & (chrom <= 22))[0]; print("SNPs", S, "autosomal", len(auto))
rowlen = -(-S // 4); G = np.memmap("v66.p1_HO.geno", dtype=np.uint8, mode="r", offset=48, shape=(N, rowlen))   # TGENO: individual-major, 48-byte header
lut = np.array([48, 49, 50, 57], dtype=np.uint8)
def write(name, rows, labels, ids):
    rows = np.asarray(rows); M = len(rows); keep = []; blocks = []; Gs = np.asarray(G[np.sort(rows)])[np.argsort(np.argsort(rows))]
    for s in range(0, len(auto), 20000):
        idx = auto[s:s + 20000]; codes = ((Gs[:, idx // 4] >> (6 - 2 * (idx % 4)).astype(np.uint8)) & 3).T
        ch = lut[codes]; obs = np.where(codes != 3, codes, 0); freq = obs.sum(1); nobs = (codes != 3).sum(1) * 2   # polymorphic in the panel
        poly = (freq > 0) & (freq < nobs); keep.append(idx[poly]); blocks.append(ch[poly])
    keep = np.concatenate(keep); geno = np.concatenate(blocks)
    a = np.empty((len(geno), M + 1), dtype=np.uint8); a[:, :M] = geno; a[:, M] = 10; a.tofile(f"{OUT}/{name}.geno")
    open(f"{OUT}/{name}.snp", "w").write("\n".join(snp[i] for i in keep) + "\n")
    pd.DataFrame(dict(id=ids, sex=0, pop=labels)).assign(sex="U").to_csv(f"{OUT}/{name}.ind", sep="\t", header=False, index=False)
    print(name, "individuals", M, "SNPs kept", len(keep), flush=True)
def panel(name, parts):
    d = pd.concat(parts); write(name, d.row.values, d["pop"].values, d.gid.values); d[["gid", "iid", "pop", "suf", "bp", "snps_ho", "diploid"]].to_csv(f"{OUT}/{name}.panel_table.csv", index=False)
panel("we_v66", [M1]); panel("world_v66", [M2]); panel("ancx_v66", [M1, AX])
