#!/usr/bin/env python3
"""Assemble the tables plotted in the Human Origins figures (AADR v66.p1): main Figs 5-6 (ho_fig.R), Supplementary worldwide figure,
PC-strip figures (ho_pc_strips.R) and the all-groups biplot (ancS_fig.R).

Consolidates the notebook steps that built these tables during the revision (biplot coordinates and orientation, axis labels in F_ST units,
population F2 joined with ADMIXTOOLS 2 on pairwise-complete site sets, smartpca population F2 from eigenvalue-weighted PCs, PC strips,
colour/shape keys of the 114 groups).

Inputs (per panel P in we_v66, world_v66, ancx_v66):
  RES/P_pcs.csv, RES/P_eig.npz, RES/P_popF2.csv      ho_v66_analysis.py
  SMARTPCA/P.evec, SMARTPCA/P.eval                    smartpca (ancx_v66: present-day individuals fitted, ancient projected with lsqproject)
  AT2/P_at2pw_f2.csv                                  v66_at2_pairwise.R
  PANELS/P.panel_table.csv, PANELS/summary_ancx.csv   build_panels_v66.py
  RES/P_het.csv                                       ho_v66_analysis.py (heterozygous calls, observed SNPs, ploidy per individual)
  DIAG                                                group_diag.py (ancient panel: group-based heterozygosity correction d_ii)
  WORLD_REGIONS                                       resources/aadr/world_regions.csv (population -> region)
  KEYS                                                resources/aadr/ancS_keys.csv (colour/shape of each group in the all-groups biplot)
  ORIENTATION                                         resources/aadr/biplot_orientation.csv (sign of each present-day biplot axis relative to smartpca, as published)
Outputs in OUT: modern_biplot.csv world_biplot_v66.csv anc_biplot_v66.csv modern_f2_v66.csv world_f2_v66.csv anc_f2_v66.csv
                modern_pcstrip.csv ancient_pcstrip.csv ancS_pcs.csv ancS_keys.csv v66_fst_variance_summary.csv v66_fst_pc_units.csv

Definitions (Theory, eq. fst_eig; Methods, "Variance explained and F_ST"): structure variance of PC k is lambda_k (hcPCA) or lambda_k - sigma2
(PPCA, sigma2 = sum_{j>10} lambda_j/(M-11)). Between-individual variance V_B = sum of the structure variances (hcPCA: all PCs; PPCA: first 10);
within-individual variance V_W = (1 - 1/M) sum_i n_i d_ii (hcPCA: heterozygosity correction d_ii, group estimate for the ancient panel; PPCA: d_ii = sigma2).
Contribution of PC k to F_ST = lambda~_k / (V_B + V_W); F_ST = V_B / (V_B + V_W); share of structure = lambda~_k / sum_{j<=10} lambda~_j.
smartpca: share of the total of its eigenvalues.
Signs of PCs are arbitrary; they are oriented to correlate positively with smartpca (present-day individuals), as in the published figures."""
import argparse, os, numpy as np, pandas as pd
ap = argparse.ArgumentParser()
for k in ("res", "smartpca", "at2", "panels", "diag", "world_regions", "keys", "orientation", "out"): ap.add_argument("--" + k, required=True)
ap.add_argument("--plot_signs", default=None)
ap.add_argument("--anc", default="ancx_v66"); ap.add_argument("--ref", default="we_v66")          # ancient panel and its present-day reference (smartpca fit)
ap.add_argument("--ancient_only", action="store_true")                                           # robustness variant: ancient-panel tables only
ap.add_argument("--align", default=None)                                                         # figdata dir of the published panel: orient PCs on it
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); O = lambda f: os.path.join(a.out, f)
K_STRIP, Q10 = 8, 10

REGION = {}
for r, ps in {"Northern Europe": "English Scottish Orcadian Icelandic Norwegian Finnish Estonian Lithuanian",
              "Western & Southern Europe": "French Basque Spanish Spanish_North Italian_North Italian_South Sicilian Sardinian Maltese Greek Albanian Canary_Islander Cypriot",
              "Eastern Europe & Volga": "Belarusian Ukrainian Russian Czech Hungarian Croatian Bulgarian Romanian Mordovian Chuvash",
              "Caucasus": "Abkhasian Adygei Balkar Chechen Georgian Kumyk Lezgin Ossetian Armenian",
              "Anatolia, Iran & Levant": "Turkish Iranian Assyrian Druze Lebanese Lebanese_Christian Lebanese_Muslim Syrian Jordanian Palestinian",
              "Arabian Peninsula": "BedouinA BedouinB Saudi",
              "Jewish populations": "Jew_Ashkenazi Jew_Georgian Jew_Iranian Jew_Iraqi Jew_Libyan Jew_Moroccan Jew_Tunisian Jew_Turkish Jew_Yemenite"}.items():
    for p in ps.split(): REGION[p] = r
WR = pd.read_csv(a.world_regions); WREGION = dict(zip(WR["pop"], WR["region"]))
SPLIT = {"Serbia_IronGates_Mesolithic": "Iron Gates Mesolithic (8,800 BP)", "Ukraine_N": "Ukraine Neolithic (7,300 BP)",
         "Russia_Samara_Eneolithic_Ekaterinovka": "Samara Eneolithic, Ekaterinovka (7,200 BP)"}
EARLY = {"Turkey_N", "Austria_N_LBK", "Germany_DerenburgMeerenstieg2_N_LBK", "Slovakia_N_LBK", "Hungary_MN_AVK"}
SHORT = {"Iron Gates Mesolithic (8,800 BP)": "Iron Gates Mesolithic (8.8 ka)", "Anatolian & early European farmers (7,100-8,200 BP)": "Anatolian & early European farmers (7.1-8.2 ka)",
         "Ukraine Neolithic (7,300 BP)": "Ukraine Neolithic (7.3 ka)", "Samara Eneolithic, Ekaterinovka (7,200 BP)": "Samara Eneolithic, Ekaterinovka (7.2 ka)",
         "Neolithic (5,000-7,000 BP)": "Neolithic (5-7 ka)", "Copper & Bronze Age (3,000-5,000 BP)": "Copper & Bronze Age (3-5 ka)"}
def era_long(p, bp):
    if p in SPLIT: return SPLIT[p]
    if p in EARLY: return "Anatolian & early European farmers (7,100-8,200 BP)"
    return "Neolithic (5,000-7,000 BP)" if bp > 5000 else "Copper & Bronze Age (3,000-5,000 BP)"
summ = pd.read_csv(os.path.join(a.panels, "summary_ancx.csv")); ERA = {p: era_long(p, bp) for p, bp in zip(summ["pop"], summ.median_bp)}
tab = pd.read_csv(os.path.join(a.panels, f"{a.anc}.panel_table.csv")); ANC = set(tab.loc[tab.bp > 0, "pop"])

def evec(n):
    e = pd.read_csv(os.path.join(a.smartpca, f"{n}.evec"), sep=r"\s+", header=None, skiprows=1)
    e.columns = ["id"] + [f"s{i}" for i in range(1, e.shape[1] - 1)] + ["pop"]; return e
ev_ = lambda n: np.loadtxt(os.path.join(a.smartpca, f"{n}.eval"))
eig = lambda n: np.load(os.path.join(a.res, f"{n}_eig.npz"))
pcs = lambda n: pd.read_csv(os.path.join(a.res, f"{n}_pcs.csv"))
DIAG = pd.read_csv(a.diag)


# ---------------------------------------------------------------- display sign convention (plot only; PCs are defined up to sign)
# resources/aadr/plot_signs.csv: panel (we_v66_strips: the present-day PC strips, whose hcPCA/PPCA start oriented on smartpca), method (smartpca | hcPCA | PPCA, matched on the start of the method label), pc, sign.
# Chosen so that the West Eurasian biplots roughly follow European geography and agree across methods; applied last, to the plotted tables only.
PS = pd.read_csv(a.plot_signs) if a.plot_signs else pd.DataFrame(columns=["panel", "method", "pc", "sign"])
def display_signs(d, panel, cols):
    """cols: dict pc number -> column name (wide tables) or None for long tables with columns PC/value"""
    for r in PS[PS.panel == panel].itertuples():
        m = d.method.astype(str).str.startswith(r.method)
        if cols is None: d.loc[m & (d.PC == int(r.pc)), "value"] *= int(r.sign)
        elif int(r.pc) in cols: d.loc[m, cols[int(r.pc)]] *= int(r.sign)
    return d

# ---------------------------------------------------------------- F_ST / variance summary (eq. fst_eig)
ANCP = a.anc; PANELS = [a.ref, ANCP] if a.ancient_only else ["we_v66", "world_v66", ANCP]; SUM = []
def within(n, key):
    """V_W for hcPCA: (1 - 1/M) sum_i n_i d_ii; d_ii from the genotype (pairwise) or from the group (ancient panel, key lh2)"""
    het = pd.read_csv(os.path.join(a.res, f"{n}_het.csv")); pl = het.ploidy.to_numpy(); M = len(het); c = 1 - 1 / M
    if key == "lh2":
        assert list(DIAG.id) == list(het.id); d = DIAG.d_group.to_numpy()
    else:
        d = 0.25 * het.n_het.to_numpy() / het.n_obs.to_numpy()
    return c * (pl * d).sum(), c, pl, c * d.sum()
for n in PANELS:
    z = eig(n); lp = z["lp"]; M = len(lp); ev = ev_(n); trC = lp.sum()
    key = "lh2" if n == ANCP else "lh"; lam = z[key]; Wh, c, pl, cd = within(n, key); Bh = lam.sum()
    sig = lp[Q10:].sum() / (M - Q10 - 1); lt = lp[:Q10] - sig; Bp = lt.sum(); Wp = c * pl.sum() * sig
    assert abs((trC - Bh) - cd) < 1e-6 * trC, (n, trC - Bh, cd)   # tr C - tr G = (1 - 1/M) sum_i d_ii
    SUM.append(dict(panel=n, M=M, trC=trC, hcpca_matrix=key, hc_between=Bh, hc_within=Wh, Fst_hcPCA_all=Bh / (Bh + Wh), Fst_hcPCA_q10=lam[:Q10].sum() / (Bh + Wh),
                    sigma2_q10=sig, pp_between=Bp, pp_within=Wp, Fst_PPCA_q10=Bp / (Bp + Wp), Fst_uncorrected_all=1.0, smartpca_evsum=ev.sum()))
SUM = pd.DataFrame(SUM); SUM.to_csv(O("v66_fst_variance_summary.csv"), index=False); SX = SUM.set_index("panel")
def units(n, key, ppca):
    """per-PC contribution to F_ST (%), share of the first ten PCs' structure (%), F_ST of the subtitle, its label"""
    r = SX.loc[n]; e = eig(n)[key]
    if ppca:
        lt = e[:Q10] - r.sigma2_q10; T = r.pp_between + r.pp_within
        return np.concatenate([lt, np.zeros(len(e) - Q10)]) / T * 100, np.concatenate([lt, np.zeros(len(e) - Q10)]) / lt.sum() * 100, r.Fst_PPCA_q10, "10 PCs"
    Wh = within(n, key)[0]; T = e.sum() + Wh
    return e / T * 100, e / e[:Q10].sum() * 100, e.sum() / T, "all PCs"
KEY = {"hcPCA (pairwise)": ("lh", False), "hcPCA (group heterozygosity)": ("lh2", False), "PPCA": ("lp", True), "PPCA (all individuals)": ("lp", True),
       "hcPCA": ("lh", False), "PPCA_strip": ("lp", True)}
def label(d, n, nk=2):
    """axis labels, F_ST (10 PCs) and per-PC percentages for each method of a biplot table"""
    for m in d.method.unique():
        i = d.method == m
        if m.startswith("smartpca"):
            ev = ev_(n); pct = 100 * ev / ev.sum()
            for k in range(nk): d.loc[i, f"pct{k+1}"] = pct[k]
            d.loc[i, "lab1"] = f"PC1 ({pct[0]:.1f}%)"; d.loc[i, "lab2"] = f"PC2 ({pct[1]:.1f}%)"; d.loc[i, "fst"] = np.nan; d.loc[i, "fstq"] = ""
        else:
            key, pp = KEY[m]; u, v, fst, fq = units(n, key, pp)
            for k in range(nk): d.loc[i, f"pct{k+1}"] = u[k]
            d.loc[i, "lab1"] = f"PC1 ({u[0]:.2f}% | {v[0]:.1f}%)"; d.loc[i, "lab2"] = f"PC2 ({u[1]:.2f}% | {v[1]:.1f}%)"; d.loc[i, "fst"] = fst; d.loc[i, "fstq"] = fq
    return d
UNITS = []
for n, ms in [(p, ["hcPCA (pairwise)", "PPCA"]) for p in PANELS[:-1]] + [(ANCP, ["PPCA (all individuals)", "hcPCA (group heterozygosity)"])]:
    for m in ms:
        key, pp = KEY[m]; u, v, fst, fq = units(n, key, pp)
        UNITS.append(dict(panel=n, method=m, Fst=fst, Fst_over=fq, Fst_first10PC=u[:Q10].sum() / 100, PC1=u[0], PC2=u[1], PC1_struct=v[0], PC2_struct=v[1]))
pd.DataFrame(UNITS).to_csv(O("v66_fst_pc_units.csv"), index=False)

REF = {"we_v66": "we_v66", "world_v66": "world_v66", a.ref: a.ref, ANCP: a.ref}     # smartpca reference panel (ancient panel: present-day fit)
def evec_scores(n):
    """smartpca coordinates for plotting on the same scale as hcPCA / PPCA: eigenvector x sqrt(eigenvalue x kappa), where
    kappa = tr(C) / sum(eigenvalues) converts smartpca's normalized eigenvalues to allele-frequency units (as for smartpca F2, Methods)"""
    e = evec(n); ev = ev_(n); kappa = SX.loc[REF[n], "trC"] / ev.sum()
    for i in range(1, e.shape[1] - 1): e[f"s{i}"] = e[f"s{i}"] * np.sqrt(ev[i - 1] * kappa)
    return e

# ---------------------------------------------------------------- population F2 tables
def f2_table(n, ref):
    pf = pd.read_csv(os.path.join(a.res, f"{n}_popF2.csv")); at = pd.read_csv(os.path.join(a.at2, f"{n}_at2pw_f2.csv"))
    key = lambda x, y: tuple(sorted((x, y))); m = {key(x, y): v for x, y, v in zip(at.pop1, at.pop2, at.at2_f2)}
    pf["at2_f2"] = [m[key(x, y)] for x, y in zip(pf.pop1, pf.pop2)]
    e = evec(n); ev = ev_(n); V = e[[f"s{i}" for i in range(1, Q10 + 1)]].to_numpy(); pop = list(e["pop"])
    kappa = SX.loc[ref, "trC"] / ev.sum()                     # smartpca eigenvalues -> allele-frequency units (reference panel)
    pops = list(dict.fromkeys(pop)); ix = {p: i for i, p in enumerate(pops)}
    Z = np.zeros((len(pop), len(pops))); Z[np.arange(len(pop)), [ix[p] for p in pop]] = 1; cnt = Z.sum(0)
    ia = np.array([ix[p] for p in pf.pop1]); ib = np.array([ix[p] for p in pf.pop2])
    for q in (2, 10):
        W = V[:, :q] * np.sqrt(ev[:q] * kappa); ZW = Z.T @ W; Sab = ZW @ ZW.T; tr = Z.T @ (W ** 2).sum(1)
        within = np.where(cnt >= 2, (np.diag(Sab) - tr) / np.maximum(cnt * (cnt - 1), 1), np.diag(Sab))
        pf[f"smartpca_{q}"] = (within[:, None] + within[None, :] - 2 * Sab / np.outer(cnt, cnt))[ia, ib]
    for q in (2, 10):
        mu = (Z.T @ V[:, :q]) / cnt[:, None]; pf[f"smartpca_unw_{q}"] = ((mu[ia] - mu[ib]) ** 2).sum(1)
    anc = ANC if n.startswith("anc") else set()
    pf["any_ancient"] = [(x in anc) or (y in anc) for x, y in zip(pf.pop1, pf.pop2)]
    return pf
if not a.ancient_only:
    f2_table("we_v66", "we_v66").to_csv(O("modern_f2_v66.csv"), index=False)
    f2_table("world_v66", "world_v66").to_csv(O("world_f2_v66.csv"), index=False)
f2_table(ANCP, a.ref).to_csv(O("anc_f2_v66.csv"), index=False)

# ---------------------------------------------------------------- biplots
def flip(x, y): return -1.0 if np.corrcoef(x, y)[0, 1] < 0 else 1.0
OR = pd.read_csv(a.orientation); ORIENT = {(r.panel, r.method, r.pc): int(r.sign) for r in OR.itertuples()}
for n, out, regmap in ([] if a.ancient_only else [("we_v66", "modern_biplot.csv", REGION), ("world_v66", "world_biplot_v66.csv", WREGION)]):
    pc = pcs(n); e = evec_scores(n); assert list(e.id) == list(pc.id)
    B = pd.concat([pd.DataFrame(dict(method="smartpca", id=e.id, pop=e["pop"], pc1=e.s1, pc2=e.s2)),
                   pd.DataFrame(dict(method="hcPCA (pairwise)", id=pc.id, pop=pc["pop"], pc1=pc.hc1, pc2=pc.hc2)),
                   pd.DataFrame(dict(method="PPCA", id=pc.id, pop=pc["pop"], pc1=pc.pp1, pc2=pc.pp2))])
    for m in ("hcPCA (pairwise)", "PPCA"):                     # deterministic orientation: positive correlation with smartpca, times the published sign
        i = B.method == m
        for c in ("pc1", "pc2"):
            B.loc[i, c] *= flip(B.loc[i, c].to_numpy(), B.loc[B.method == "smartpca", c].to_numpy()) * ORIENT.get((n, m, c), 1)
    B["region"] = B["pop"].map(regmap); display_signs(label(B, n), n, {1: "pc1", 2: "pc2"}).to_csv(O(out), index=False)
def align(d, f, cols, by=None):
    """robustness variant: flip each method's PCs to correlate positively (over individuals) with the published panel's table f"""
    if not a.align: return d
    r = pd.read_csv(os.path.join(a.align, f)); by = by or ["method"]
    for k, g in d.groupby(by):
        k = k if isinstance(k, tuple) else (k,); m = np.logical_and.reduce([d[b] == v for b, v in zip(by, k)])
        rr = r[np.logical_and.reduce([r[b] == v for b, v in zip(by, k)])].set_index("id")
        for c in cols:
            if np.corrcoef(d.loc[m, c], rr.loc[d.loc[m, "id"], c])[0, 1] < 0: d.loc[m, c] *= -1
    return d
n = ANCP; pc = pcs(n); e = evec_scores(n); assert list(e.id) == list(pc.id)
anc_ind = pc["pop"].isin(ANC).to_numpy()
A = [pd.DataFrame(dict(method="smartpca (ancient projected)", id=e.id, pop=e["pop"], pc1=e.s1, pc2=e.s2))]
ref_pop = A[0][~anc_ind].groupby("pop")[["pc1", "pc2"]].mean()
P_ = pd.DataFrame(dict(method="PPCA (all individuals)", id=pc.id, pop=pc["pop"], pc1=pc.pp1, pc2=pc.pp2))
for c in ("pc1", "pc2"):                                        # orient on present-day population means
    x = P_[~anc_ind].groupby("pop")[c].mean(); P_[c] *= flip(x, ref_pop.loc[x.index, c])
H_ = pd.DataFrame(dict(method="hcPCA (group heterozygosity)", id=pc.id, pop=pc["pop"], pc1=pc.hg1, pc2=pc.hg2))
for c in ("pc1", "pc2"):                                        # orient on present-day individuals
    H_[c] *= flip(H_.loc[~anc_ind, c], A[0].loc[~anc_ind, c])
A = pd.concat(A + [P_, H_]); A["ancient"] = A["pop"].isin(ANC); A["region"] = A["pop"].map(REGION); A["era"] = A["pop"].map(ERA).map(lambda x: SHORT.get(x, x))
A = align(display_signs(label(A, n), "ancx_v66", {1: "pc1", 2: "pc2"}), "anc_biplot_v66.csv", ["pc1", "pc2"]); A[["method", "id", "pop", "pc1", "pc2", "ancient", "region", "era", "pct1", "pct2", "lab1", "lab2", "fst", "fstq"]].to_csv(O("anc_biplot_v66.csv"), index=False)

# ---------------------------------------------------------------- PC strips (first 8 PCs; PC scores)
def strips(n, ancient):
    pc = pcs(n); e = evec_scores(n); ev = ev_(n); K = K_STRIP     # PC scores in allele-frequency units
    anc = pc["pop"].isin(ANC).to_numpy() if ancient else np.zeros(len(pc), bool)
    rows = [pd.DataFrame(dict(method="smartpca", PC=i + 1, pct=100 * ev[i] / ev.sum(), share=np.nan, id=e.id, pop=e["pop"], value=e[f"s{i+1}"])) for i in range(K)]
    uP, sP = units(n, "lp", True)[:2]; uH, sH = units(n, "lh2" if ancient else "lh", False)[:2]
    pp = []
    for i in range(K):
        v = pc[f"pp{i+1}"] * flip(pc.loc[~anc, f"pp{i+1}"], e.loc[~anc, f"s{i+1}"])
        pp.append(pd.DataFrame(dict(method="PPCA", PC=i + 1, pct=uP[i], share=sP[i], id=pc.id, pop=pc["pop"], value=v)))
    hc = []
    for i in range(K):
        col = f"hg{i+1}" if ancient else f"hc{i+1}"
        refv = pp[i].value if ancient else e[f"s{i+1}"]                  # ancient: oriented on PPCA (all individuals); present-day: on smartpca
        sel = np.ones(len(pc), bool) if ancient else ~anc
        hc.append(pd.DataFrame(dict(method="hcPCA", PC=i + 1, pct=uH[i], share=sH[i], id=pc.id, pop=pc["pop"], value=pc[col] * flip(pc.loc[sel, col], refv[sel]))))
    R = pd.concat(rows + hc + pp); R["region"] = R["pop"].map(REGION)
    R["ancient"] = R["pop"].isin(ANC) if ancient else False; R["era"] = R["pop"].map(ERA) if ancient else np.nan
    return R
if not a.ancient_only: display_signs(strips("we_v66", False), "we_v66_strips", None).to_csv(O("modern_pcstrip.csv"), index=False)
align(display_signs(strips(ANCP, True), "ancx_v66", None), "ancient_pcstrip.csv", ["value"], ["method", "PC"]).to_csv(O("ancient_pcstrip.csv"), index=False)

# ---------------------------------------------------------------- all-groups biplot (PC1-PC4) and its colour/shape key
n = ANCP; pc = pcs(n); e = evec_scores(n)
cat = A.drop_duplicates("pop").set_index("pop").apply(lambda r: r.era if r.ancient else r.region, axis=1)
L = []
for m, cols, src in [("smartpca (ancient projected)", ["s1", "s2", "s3", "s4"], e), ("hcPCA (group heterozygosity)", ["hg1", "hg2", "hg3", "hg4"], pc),
                     ("PPCA (all individuals)", ["pp1", "pp2", "pp3", "pp4"], pc)]:
    L.append(pd.DataFrame(dict(method=m, id=src.id, pop=src["pop"], **{f"PC{i+1}": src[c].values for i, c in enumerate(cols)})))
L = pd.concat(L); L["ancient"] = L["pop"].isin(ANC); L["cat"] = L["pop"].map(cat)
ref = L[(L.method.str.startswith("smartpca")) & ~L.ancient].set_index("id")
for m in L.method.unique()[1:]:
    for c in ("PC1", "PC2", "PC3", "PC4"):
        s = (L.method == m) & ~L.ancient
        if np.corrcoef(L.loc[s, c], ref.loc[L.loc[s, "id"], c])[0, 1] < 0: L.loc[L.method == m, c] *= -1
L = align(display_signs(label(L, n, nk=4), "ancx_v66", {1: "PC1", 2: "PC2"}), "ancS_pcs.csv", ["PC1", "PC2", "PC3", "PC4"]); L.to_csv(O("ancS_pcs.csv"), index=False)
# colour/shape key of the 114 groups: curated legend (resources/aadr/ancS_keys.csv, the key of the published figure); checked against the panel
G = pd.read_csv(a.keys)
assert set(G["pop"]) == set(cat.index) and (G.set_index("pop").cat.reindex(cat.index) == cat).all(), "group key does not match the panel"
assert not G[["col", "shape"]].duplicated().any()
G.to_csv(O("ancS_keys.csv"), index=False); print("ok", a.out)
