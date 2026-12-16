"""Stage numbers: numbers.csv (id, value, source_file, description): summary values of every analysis in the manuscript, read from pipeline
outputs only (Snakemake `script:`). A value whose input is missing is left empty and its description says why. Smoke-profile values are
pipeline tests, not results (see the `profile` row). Matching each quoted sentence of main.tex to an id is done by hand (README)."""
import os, re, numpy as np, pandas as pd
sn = snakemake; I = sn.input; rows = []
rel = lambda p: os.path.relpath(str(p), os.getcwd())
slug = lambda s: re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_")
def add(id_, fn, src, desc):
    try: v = fn()
    except Exception as e: v = ""; desc = f"{desc} [NOT AVAILABLE: {type(e).__name__}: {str(e)[:80]}]"
    rows.append(dict(id=id_, value=v, source_file=rel(src), description=desc))
rows.append(dict(id="profile", value=sn.params.profile, source_file="config", description="workflow profile (smoke = pipeline test; values are not results)"))
Q = sn.params.q
# ------------------------------------------------------------------ Fig 2 example replicate (mu = 0.05, run 1)
d2 = sn.params.fig2dir; f = pd.read_csv(f"{d2}/fig2_fstats.csv"); pct = pd.read_csv(f"{d2}/fig2_pct_all_methods.csv")
for _, r in f.iterrows(): add("fig2_" + slug(r.statistic), lambda r=r: r.value, f"{d2}/fig2_fstats.csv", f"Fig 2 example replicate (PPCA, q={Q}, M-q-1, population design): {r.statistic}")
add("fig2_n_snps", lambda: int(f.n_snps[0]), f"{d2}/fig2_fstats.csv", "SNPs in the example replicate")
for _, r in pct.iterrows():
    add(f"fig2_{slug(r.method)}_pc{int(r.PC)}_pct", lambda r=r: r.pct, f"{d2}/fig2_pct_all_methods.csv", f"{r.method}: variance share of PC{int(r.PC)} (total structure for corrected methods, observed for classical PCA)")
    add(f"fig2_{slug(r.method)}_pc{int(r.PC)}_observed_pct", lambda r=r: r.observed_pct, f"{d2}/fig2_pct_all_methods.csv", f"{r.method}: PC{int(r.PC)} share of observed variance (%)")
# ------------------------------------------------------------------ Fig 2D: shallow divergence
dv = pd.read_csv(I.div)
for _, r in dv.iterrows():
    add(f"div_sp{int(r.sp)}_{slug(r.design)}_{slug(r.method)}_{r.stat}_rmse_pct", lambda r=r: r.rmse, I.div, f"RMSE (% of true value), time scaling x{r.scale_factor:g}, {r.design}, {r.method}, {r.stat}")
# ------------------------------------------------------------------ Fig 3: F2(X1,X4) against the number of PCs
f3 = pd.read_csv(I.fig3); ref = pd.read_csv(I.fig3_ref)
for (sp, panel, m), g in f3.groupby(["sp", "panel", "method"]):
    for q in sorted({Q, int(g.npcs.max())} & set(g.npcs.astype(int))):
        add(f"fig3_sp{sp}_{slug(panel)}_{slug(m)}_q{q}_mean", lambda g=g, q=q: g[g.npcs == q].F2.iloc[0], I.fig3, f"Fig 3: mean F2(X1,X4), time scaling sp={sp}, {panel}, {m}, {q} PCs")
for _, r in ref.iterrows(): add(f"fig3_ref_sp{r.sp}_{slug(r.panel)}_{slug(r.type)}", lambda r=r: r.value, I.fig3_ref, f"Fig 3 reference line: {r.type}, sp={r.sp}, {r.panel}")
# ------------------------------------------------------------------ exact identities and ADMIXTOOLS 2 ploidy inference
eq = pd.read_csv(I.equality)
for d in ("population", "individual"):
    add(f"equality_{d}_max_abs_diff", lambda d=d: eq[eq.design == d].abs_diff.max(), I.equality, f"max |hcPCA all PCs ({d} design) - ADMIXTOOLS 2 (adjust_pseudohaploid=FALSE, poly_only=FALSE)|")
pl = pd.read_csv(I.ploidy)
add("ploidy_n_individuals", lambda: int(pl.n_individuals.sum()), I.ploidy, "simulated diploid individuals checked for ADMIXTOOLS 2 ploidy inference")
add("ploidy_n_no_het_first1000", lambda: int(pl.n_no_het_in_first_1000.sum()), I.ploidy, "individuals without a heterozygote among the first 1,000 SNPs (treated as haploid by default)")
# ------------------------------------------------------------------ Supplementary Fig. S2: missing-data F4 tests (scenario B)
rt = pd.read_csv(I.f4rates)
for _, r in rt.iterrows(): add(f"figS2_{r.method}_{slug(r['what'])}_k", lambda r=r: int(r.k), I.f4rates, f"Fig S2: {r.method}, {r['what']}: count of n={int(r.n)}")
sm = pd.read_csv(I.f4sum)
for _, r in sm.iterrows():
    for c in ("mean_diff_e4", "se_mean_diff_e4", "median_se_e4"):
        if c in sm: add(f"figS2_{r.method}_{c}", lambda r=r, c=c: r[c], I.f4sum, f"Fig S2: {r.method}: {c}")
af = pd.read_csv(I.allf4)
if "em_iterations_ppca9" in af or any(c.startswith("em_iters_") for c in af):
    c = [c for c in af if c.startswith("em_iters_")][0]
    add("figS2_em_iterations_median", lambda: af[c].median(), I.allf4, "EM imputation (PPCA, 9 PCs): median iterations used (cap em.max_iters)")
    add("figS2_em_iterations_max", lambda: af[c].max(), I.allf4, "EM imputation: maximum iterations used")
    add("figS2_em_runs_at_cap", lambda: int((af.drop_duplicates(["mu", "run"])[c] >= sn.params.em_max).sum()), I.allf4, "replicates in which EM stopped at the iteration cap")
qd = pd.read_csv(I.quartet); f4i = pd.read_csv(I.f4in)
a = f4i[f4i.method == "at2_allsnps"][["mu", "run", "f4_jk"]].merge(qd.assign(mu=qd.mu.astype(float))[["mu", "run", "F4_hcpca"]], on=["mu", "run"])
add("quartet_hcpca_vs_at2_allsnps_max_abs_diff", lambda: (a.f4_jk - a.F4_hcpca).abs().max(), I.f4in, "max |F4 hcPCA (all PCs, quartet-complete SNPs) - ADMIXTOOLS 2 allsnps=TRUE|")
# ------------------------------------------------------------------ random graphs (Fig 4)
gB = pd.read_csv(I.gB)
for _, r in gB.iterrows(): add(f"graphs_B_{r.stat}_depth{int(r.depth)}_{slug(r.method)}_median", lambda r=r: r["median"], I.gB, f"median NRMSE of {r.stat}, root age {int(r.depth)}, {r.method}")
gq = pd.read_csv(I.gq)
for _, r in gq.iterrows(): add(f"graphs_qedge_{r.depth}_median", lambda r=r: r["median"], I.gq, f"median hcPCA noise edge, root age {r.depth}")
# ------------------------------------------------------------------ Human Origins (Figs 5-6, Supplementary AADR figures)
if sn.params.aadr:
    for panel, fn in (("modern", I.f2_modern), ("world", I.f2_world), ("ancient", I.f2_anc)):
        F = pd.read_csv(fn); F["any_ancient"] = F.any_ancient.astype(str).str.upper().eq("TRUE")
        for c in [c for c in F if re.match(r"^(smartpca|hcind|ppind|hcgind|hcpop|pppop)_(\d+|all)$", c)]:
            add(f"aadr_{panel}_r_{c}", lambda F=F, c=c: np.corrcoef(F[c], F.at2_f2)[0, 1], fn, f"{panel} panel: Pearson r of {c} with ADMIXTOOLS 2 F2 (pairwise complete), all pairs")
            add(f"aadr_{panel}_meanratio_{c}", lambda F=F, c=c: F[c].mean() / F.at2_f2.mean(), fn, f"{panel} panel: mean {c} / mean ADMIXTOOLS 2 F2")
            if panel == "ancient": add(f"aadr_{panel}_r_{c}_presentday", lambda F=F, c=c: np.corrcoef(F.loc[~F.any_ancient, c], F.loc[~F.any_ancient, "at2_f2"])[0, 1], fn, f"{panel} panel: r of {c}, present-day pairs only")
        add(f"aadr_{panel}_n_pairs", lambda F=F: len(F), fn, f"{panel} panel: population pairs"); add(f"aadr_{panel}_qedge_ind", lambda F=F: int(F.qedge_ind.iloc[0]), fn, f"{panel} panel: individual hcPCA noise edge")
    S = pd.read_csv(I.fst)
    for _, r in S.iterrows():
        for c in ("M", "Fst_hcPCA_all", "Fst_PPCA_q10", "sigma2_q10", "hc_between", "hc_within", "pp_between", "pp_within"): add(f"aadr_{r.panel}_{c}", lambda r=r, c=c: r[c], I.fst, f"{r.panel}: {c}")
    U = pd.read_csv(I.units)
    for _, r in U.iterrows():
        for c in ("Fst", "PC1", "PC2", "PC1_struct", "PC2_struct"): add(f"aadr_{r.panel}_{slug(r.method)}_{c}", lambda r=r, c=c: r[c], I.units, f"{r.panel}, {r.method}: {c} (PC values in % of observed variance / % of full structure)")
    md = pd.read_csv(I.f3mds)
    add("aadr_ancx_f3mds_r_dim1_hcpca_pc1", lambda: md.r_dim1_hcpca_pc1.iloc[0], I.f3mds, "ancient panel: r of MDS dimension 1 (1 - outgroup f3, individuals) with hcPCA PC1 (Supplementary Fig. S8)")
    add("aadr_ancx_f3mds_r_dim2_hcpca_pc2", lambda: md.r_dim2_hcpca_pc2.iloc[0], I.f3mds, "ancient panel: r of MDS dimension 2 with hcPCA PC2")
    add("aadr_ancx_f3mds_pct_dim1", lambda: md.pct1.iloc[0], I.f3mds, "ancient panel: % of positive MDS eigenvalues, dimension 1")
else:
    rows.append(dict(id="aadr", value="", source_file="not produced", description="Human Origins values need aadr.enabled: true and the AADR v66.p1 HO files (config aadr.input_dir)"))
os.makedirs(os.path.dirname(str(sn.output[0])), exist_ok=True)
pd.DataFrame(rows, columns=["id", "value", "source_file", "description"]).to_csv(sn.output[0], index=False)
