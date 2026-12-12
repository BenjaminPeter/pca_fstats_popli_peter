"""Stage figures: Fig 2B (shallow divergence). Error = (estimate - per-replicate truth) / (mean truth over replicates at that scaling) x 100;
RMSE over replicates with a 95% bootstrap interval (resamples of replicates; seed from the global seed scheme). q = Q PCs; PPCA divisor M-q-1.
ADMIXTOOLS 2: complete data, adjust_pseudohaploid=FALSE, poly_only=FALSE. Stat f2 = F2(X1,X2), f3 = F3(X2; X1, X3), f3x = F3(X10; X1, X2) (Fig 2D), per-site scale."""
import pandas as pd, numpy as np
sn = snakemake; rng = np.random.default_rng(int(sn.params.seed)); B = int(sn.params.nboot)
raw = []
for sp, run, cdiv, meta, ai, ap, fy, ty, ayi, ayp in zip(sn.params.sps, sn.params.runs, sn.input.div, sn.input.meta, sn.input.at2_ind, sn.input.at2_pop, sn.input.f3y, sn.input.truey, sn.input.at2y_ind, sn.input.at2y_pop):
    c = pd.read_csv(cdiv); m = pd.read_csv(meta).iloc[0]
    cy = pd.read_csv(fy).set_index(["design", "method"]).f3y; MULt = float(sn.params.mul); ty_v = float(np.loadtxt(ty, delimiter=",")) * MULt / m.n_snps   # truth per SNP
    for _, r in c.iterrows(): raw.append(dict(sp=sp, run=run, design=r.design.lower(), method=r.method, f2=r.f2, f3=r.f3, f3x=r.f3x, f3y=cy[(r.design, r.method)], t3y=ty_v, t2=m.true_f2_X1X2, t3=m.true_f3_X2_X1X3, t3x=m.true_f3_X10_X1X2))
    for f, ay, dn in ((ai, ayi, "individual-based"), (ap, ayp, "population-based")):
        a = pd.read_csv(f).set_index("statistic").value
        raw.append(dict(sp=sp, run=run, design=dn, method="ADMIXTOOLS 2", f2=a["f2(pop1,pop2)"], f3=a["f3(pop2;pop1,pop3)"], f3x=a["f3(pop10;pop1,pop2)"], f3y=pd.read_csv(ay).set_index("statistic").value["f3(pop8;pop2,pop3)"], t3y=ty_v, t2=m.true_f2_X1X2, t3=m.true_f3_X2_X1X3, t3x=m.true_f3_X10_X1X2))
raw = pd.DataFrame(raw); raw.to_csv(sn.output.raw, index=False)
mt = raw.drop_duplicates(["sp", "run"]).groupby("sp")[["t2", "t3", "t3x", "t3y"]].mean()
rng2 = np.random.default_rng(int(sn.params.seed) + 1)   # separate stream: bootstrap CI of the mean estimate (leaves the RMSE intervals unchanged)
out = []
for (sp, d, m), g in raw.groupby(["sp", "design", "method"]):
    for stat, t in (("f2", "t2"), ("f3", "t3"), ("f3x", "t3x"), ("f3y", "t3y")):
        err = ((g[stat] - g[t]) / abs(mt.loc[sp, t]) * 100).values
        rm = np.sqrt((err ** 2).mean()); bs = [np.sqrt((err[rng.integers(0, len(err), len(err))] ** 2).mean()) for _ in range(B)]
        bm = [g[stat].values[rng2.integers(0, len(g), len(g))].mean() for _ in range(B)]
        out.append(dict(sp=sp, scale_factor=sp / 1000, design=d, method=m, stat=stat, n=len(err), rmse=rm, lo=np.quantile(bs, .025), hi=np.quantile(bs, .975), bias_pct=err.mean(),
                        est_mean=g[stat].mean(), est_lo=np.quantile(bm, .025), est_hi=np.quantile(bm, .975), truth_mean=mt.loc[sp, t]))
pd.DataFrame(out).to_csv(sn.output.ci, index=False)
