"""Fig 2D: two mean F3 estimates and 95% bootstrap intervals across replicates."""
import pandas as pd, numpy as np
sn = snakemake; B = int(sn.params.nboot)
raw = []
for sp, run, cdiv, meta, ai, ap, fy, ty, ayi, ayp in zip(sn.params.sps, sn.params.runs, sn.input.div, sn.input.meta, sn.input.at2_ind, sn.input.at2_pop, sn.input.f3y, sn.input.truey, sn.input.at2y_ind, sn.input.at2y_pop):
    c = pd.read_csv(cdiv); m = pd.read_csv(meta).iloc[0]
    cy = pd.read_csv(fy).set_index(["design", "method"]).f3y; MULt = float(sn.params.mul); ty_v = float(np.loadtxt(ty, delimiter=",")) * MULt / m.n_snps   # truth per SNP
    for _, r in c.iterrows(): raw.append(dict(sp=sp, run=run, design=r.design.lower(), method=r.method, f3x=r.f3x, f3y=cy[(r.design, r.method)], t3y=ty_v, t3x=m.true_f3_X10_X1X2))
    for f, ay, dn in ((ai, ayi, "individual-based"), (ap, ayp, "population-based")):
        a = pd.read_csv(f).set_index("statistic").value
        raw.append(dict(sp=sp, run=run, design=dn, method="ADMIXTOOLS 2", f3x=a["f3(pop10;pop1,pop2)"], f3y=pd.read_csv(ay).set_index("statistic").value["f3(pop8;pop2,pop3)"], t3y=ty_v, t3x=m.true_f3_X10_X1X2))
raw = pd.DataFrame(raw); raw.to_csv(sn.output.raw, index=False)
mt = raw.drop_duplicates(["sp", "run"]).groupby("sp")[["t3x", "t3y"]].mean()
rng = np.random.default_rng(int(sn.params.seed) + 1)
out = []
for (sp, d, m), g in raw.groupby(["sp", "design", "method"]):
    # Preserve the published bootstrap stream by skipping two unused index arrays.
    rng.integers(0, len(g), size=(2, B, len(g)))
    for stat, t in (("f3x", "t3x"), ("f3y", "t3y")):
        indices = rng.integers(0, len(g), size=(B, len(g)))
        bm = g[stat].to_numpy()[indices].mean(axis=1)
        out.append(dict(sp=sp, scale_factor=sp / 1000, design=d, method=m, stat=stat, n=len(g),
                        est_mean=g[stat].mean(), est_lo=np.quantile(bm, .025), est_hi=np.quantile(bm, .975), truth_mean=mt.loc[sp, t]))
pd.DataFrame(out).to_csv(sn.output.ci, index=False)
