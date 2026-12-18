"""Stage figures: Fig 3 (complete and missing data) inputs at every time scaling sp: mean and SD over runs of F2(X1,X4)
against the number of PCs; ADMIXTOOLS 2 reference (complete data: extract_f2; missing data: SNPs observed in both individuals);
truth = mean over runs of the true F2(X1,X4) per site; uncorrected F2 (classical PCA all PCs / naive pairwise). Per-site scale."""
import pandas as pd, numpy as np
sn = snakemake; sps, runs = sn.params.sps, sn.params.runs
get = lambda f: pd.read_csv(f).set_index("statistic").value["f2(X1,X4)"]
des = {"Population-based": "complete_pop", "Individual-based": "complete_ind"}
cur, md, meta, a2 = [], [], [], []
for k, (sp, run) in enumerate(zip(sps, runs)):
    c = pd.read_csv(sn.input.complete[k]); c["sp"] = sp; c["run"] = run; cur.append(c)
    m = pd.read_csv(sn.input.meta[k]); m["sp"] = sp; meta.append(m)
    a2 += [dict(sp=sp, run=run, panel="complete_pop", ref="ADMIXTOOLS 2", value=get(sn.input.at2_pop[k])),
           dict(sp=sp, run=run, panel="complete_ind", ref="ADMIXTOOLS 2", value=get(sn.input.at2_ind[k]))]
    for j, sc in enumerate("AB"):
        x = pd.read_csv(sn.input.missing[2 * k + j]); x["sp"] = sp; md.append(x)
        a2 += [dict(sp=sp, run=run, panel="missing_" + sc, ref="ADMIXTOOLS 2", value=get(sn.input.at2_mm[2 * k + j]))]
cur = pd.concat(cur); md = pd.concat(md); meta = pd.concat(meta); a2 = pd.DataFrame(a2)
rows = []
for (sp, d, m, q), g in cur[cur.method != "uncorrected (all PCs)"].groupby(["sp", "design", "method", "q"]):
    rows.append(dict(sp=sp, panel=des[d], method=m, npcs=q, n_runs=len(g), F2=g.f2_X1X4.mean(), SD=g.f2_X1X4.std(ddof=1)))
mp = md[md.strategy.isin(["pairwise", "corrected_em", "corrected_em_hc"])].copy()
mp.loc[mp.strategy == "corrected_em", "method"] = "PPCA (EM)"
mp.loc[mp.strategy == "corrected_em_hc", "method"] = "hcPCA (EM)"
assert not mp.duplicated(["sp", "run", "scenario", "method", "npcs"]).any()
for (sp, sc, m, q), g in mp.groupby(["sp", "scenario", "method", "npcs"]):
    rows.append(dict(sp=sp, panel="missing_" + sc, method=m, npcs=q, n_runs=len(g), F2=g.f2_per_site.mean(), SD=g.f2_per_site.std(ddof=1)))
out = pd.DataFrame(rows)
for (sp, pn, r), g in a2.groupby(["sp", "panel", "ref"]):
    rows.append(dict(sp=sp, panel=pn, method=r, npcs=int(out[(out.sp == sp) & (out.panel == pn)].npcs.max()), n_runs=len(g), F2=g.value.mean(), SD=g.value.std(ddof=1)))
out = pd.DataFrame(rows); out["all_pcs"] = out.npcs == out.groupby(["sp", "panel"]).npcs.transform("max")
out.to_csv(sn.output.data, index=False)
ref = []
for sp, g in meta.groupby("sp"):
    tr = g["true_f2(X1,X4)"].mean()
    for pn in ["complete_pop", "complete_ind", "missing_A", "missing_B"]:
        if pn.startswith("complete"):
            d = [k for k, v in des.items() if v == pn][0]; u = cur[(cur.sp == sp) & (cur.method == "uncorrected (all PCs)") & (cur.design == d)].f2_X1X4.mean()
        else:
            u = md[(md.sp == sp) & (md.strategy == "naive") & (md.scenario == pn[-1])].f2_per_site.mean()
        ref += [dict(sp=sp, panel=pn, type="true", value=tr), dict(sp=sp, panel=pn, type="uncorrected", value=u)]
pd.DataFrame(ref).to_csv(sn.output.ref, index=False)
