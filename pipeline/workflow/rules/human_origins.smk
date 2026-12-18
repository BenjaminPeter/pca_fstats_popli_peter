# Human Origins data (AADR v66.p1): three panels -- present-day West Eurasia (we_v66), worldwide (world_v66) and
# West Eurasia + ancient individuals (ancx_v66) -- plus a robustness check with pseudo-haploid present-day individuals.
# Individual-level hcPCA (pairwise observed-site-corrected) and PPCA (PPCA-EM), smartpca, ADMIXTOOLS 2.
# Figs 5, 6 and Supplementary Figs S4-S9, Table S1.

AADR_FILES = multiext(AADR_DIR + "/", "HO.ind", "HO.anno", "HO.snp", "v66.p1_HO.geno")


def panel_files(panel):
    return multiext(f"{AADR_WORK}/panels/{panel}", ".geno", ".snp", ".ind")


rule build_panels:
    """Panel membership and EIGENSTRAT files (autosomal SNPs polymorphic in each panel)."""
    input: AADR_FILES
    output:
        expand(AADR_WORK + "/panels/{p}.{e}", p=PANELS, e=["geno", "snp", "ind", "panel_table.csv"]),
        AADR_WORK + "/panels/summary_ancx.csv",
    log: LOGS + "/aadr_panels.log"
    resources: mem_mb=20000, runtime=120
    shell: "python {SCRIPTS}/build_panels_v66.py {AADR_DIR} {AADR_RES} {AADR_WORK}/panels > {log} 2>&1"


rule pseudohaploid_panel:
    """Robustness check: every present-day individual made pseudo-haploid (one random allele per heterozygous call)."""
    input:
        lambda w: multiext(AADR_WORK + "/panels/" + PSEUDOHAPLOID_PANELS[w.panel], ".geno", ".snp", ".ind", ".panel_table.csv"),
        snp=AADR_DIR + "/HO.snp",
    output: multiext(AADR_WORK + "/panels/{panel}", ".geno", ".snp", ".ind", ".panel_table.csv")
    wildcard_constraints: panel="|".join(PSEUDOHAPLOID_PANELS)
    params:
        source=lambda w: PSEUDOHAPLOID_PANELS[w.panel],
        seed=seed("pseudohaploid_present_day"),
    log: LOGS + "/aadr_pseudohaploid_{panel}.log"
    resources: mem_mb=8000, runtime=60
    shell:
        "python {SCRIPTS}/pseudohaploidize_panel.py {AADR_WORK}/panels {params.source} {wildcards.panel}"
        " {input.snp} {params.seed} > {log} 2>&1"


rule pca_panel:
    """Individual-level hcPCA and PPCA (PPCA-EM refitted for every number of PCs), population F2 at several q."""
    input: panel_files("{panel}")
    output: multiext(AADR_WORK + "/res/{panel}", "_pcs.csv", "_eig.npz", "_het.csv", "_popF2.csv")
    log: LOGS + "/aadr_analysis_{panel}.log"
    threads: 4
    resources: mem_mb=4000, runtime=1440
    shell: "python {SCRIPTS}/ho_v66_analysis.py {AADR_WORK}/panels {wildcards.panel} {AADR_WORK}/res/{wildcards.panel} > {log} 2>&1"


rule group_heterozygosity:
    """Group-based heterozygosity correction of the ancient panel."""
    input:
        AADR_WORK + "/panels/{panel}.geno",
        AADR_WORK + "/res/{panel}_het.csv",
        AADR_WORK + "/res/{panel}_eig.npz",
    output: AADR_WORK + "/res/{panel}_diag.csv"
    wildcard_constraints: panel="ancx_v66|ancxph_v66"
    log: LOGS + "/aadr_group_diag_{panel}.log"
    resources: mem_mb=12000, runtime=60
    shell: "python {SCRIPTS}/group_diag.py {AADR_WORK}/panels {wildcards.panel} {AADR_WORK}/res {output} > {log} 2>&1"


rule smartpca:
    """smartpca (EIGENSOFT 9.0.0), no outlier removal; ancient panel: present-day individuals fitted, ancient projected."""
    input: panel_files("{panel}")
    output:
        evec=AADR_WORK + "/smartpca/{panel}.evec",
        eval=AADR_WORK + "/smartpca/{panel}.eval",
    params:
        par=AADR_WORK + "/smartpca/{panel}.par",
        poplist=AADR_RES + "/we_v66.poplist",
        pcs=config["aadr"]["smartpca_pcs"],
        project=lambda w: w.panel in ("ancx_v66", "ancxph_v66"),
    log: LOGS + "/aadr_smartpca_{panel}.log"
    threads: 4
    resources: mem_mb=16000, runtime=240
    run:
        geno, snp, ind = input
        lines = [f"genotypename: {geno}", f"snpname: {snp}", f"indivname: {ind}",
                 f"evecoutname: {output.evec}", f"evaloutname: {output.eval}",
                 f"numoutevec: {params.pcs}", "numoutlieriter: 0", f"numthreads: {threads}"]
        if params.project:
            lines += [f"poplistname: {params.poplist}", "lsqproject: YES"]
        with open(params.par, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        shell("smartpca -p {params.par} > {log} 2>&1")


rule admixtools2_panel:
    """ADMIXTOOLS 2 population F2 on pairwise-complete site sets (at least 2 observed alleles in both groups)."""
    input: panel_files("{panel}")
    output: AADR_WORK + "/at2/{panel}_at2pw_f2.csv"
    log: LOGS + "/aadr_at2_{panel}.log"
    resources: at2=1, mem_mb=24000, runtime=240
    shell: "Rscript {SCRIPTS}/v66_at2_pairwise.R {AADR_WORK}/panels {wildcards.panel} {AADR_WORK}/at2 > {log} 2>&1"


# ------------------------------------------------------------------ tables for the figures
FIGDATA_FILES = [FIGDATA + "/" + f for f in [
    "modern_biplot.csv", "world_biplot_v66.csv", "anc_biplot_v66.csv", "modern_f2_v66.csv", "world_f2_v66.csv",
    "anc_f2_v66.csv", "modern_pcstrip.csv", "ancient_pcstrip.csv", "ancS_pcs.csv", "ancS_keys.csv",
    "v66_fst_variance_summary.csv", "v66_fst_pc_units.csv"]]
STYLE_ARGS = (f"--world_regions {AADR_RES}/world_regions.csv --keys {AADR_RES}/ancS_keys.csv"
              f" --orientation {AADR_RES}/biplot_orientation.csv --plot_signs {AADR_RES}/plot_signs.csv")

rule figure_data_panels:
    """Tables plotted in Figs 5-6 and S4-S8; variance shares and per-PC contributions."""
    input:
        expand(AADR_WORK + "/res/{p}_{f}", p=PANELS, f=["pcs.csv", "eig.npz", "het.csv", "popF2.csv"]),
        expand(AADR_WORK + "/smartpca/{p}.{e}", p=PANELS, e=["evec", "eval"]),
        expand(AADR_WORK + "/at2/{p}_at2pw_f2.csv", p=PANELS),
        AADR_WORK + "/panels/summary_ancx.csv",
        AADR_WORK + "/panels/ancx_v66.panel_table.csv",
        diag=AADR_WORK + "/res/ancx_v66_diag.csv",
        signs=AADR_RES + "/plot_signs.csv",
    output: FIGDATA_FILES
    log: LOGS + "/aadr_figdata.log"
    shell:
        "python {SCRIPTS}/aadr_figdata.py --res {AADR_WORK}/res --smartpca {AADR_WORK}/smartpca --at2 {AADR_WORK}/at2"
        " --panels {AADR_WORK}/panels --diag {input.diag} {STYLE_ARGS} --out {FIGDATA} > {log} 2>&1"


FIGDATA_PH_FILES = [FIGDATA_PH + "/" + f for f in [
    "anc_biplot_v66.csv", "anc_f2_v66.csv", "ancient_pcstrip.csv", "v66_fst_variance_summary.csv", "v66_fst_pc_units.csv"]]

rule reference_trace:
    """Scale of the pseudo-haploid present-day reference panel (smartpca normalization)."""
    input: panel_files("weph_v66")
    output: AADR_WORK + "/res/weph_v66_trace.npy"
    resources: mem_mb=4000, runtime=60
    shell: "python {SCRIPTS}/reference_trace.py {AADR_WORK}/panels weph_v66 {output}"


rule figure_data_pseudohaploid:
    """Fig S7: Fig 6 tables for the ancient panel with pseudo-haploid present-day individuals; PC signs aligned to Fig 6."""
    input:
        expand(AADR_WORK + "/res/ancxph_v66_{f}", f=["pcs.csv", "eig.npz", "het.csv", "popF2.csv"]),
        AADR_WORK + "/res/weph_v66_trace.npy",
        expand(AADR_WORK + "/smartpca/ancxph_v66.{e}", e=["evec", "eval"]),
        AADR_WORK + "/at2/ancxph_v66_at2pw_f2.csv",
        AADR_WORK + "/panels/summary_ancx.csv",
        AADR_WORK + "/panels/ancxph_v66.panel_table.csv",
        diag=AADR_WORK + "/res/ancxph_v66_diag.csv",
        signs=AADR_RES + "/plot_signs.csv",
        align=FIGDATA + "/anc_biplot_v66.csv",
    output: FIGDATA_PH_FILES
    log: LOGS + "/aadr_figdata_ph.log"
    shell:
        "python {SCRIPTS}/aadr_figdata.py --ancient_only --anc ancxph_v66 --ref weph_v66 --align {FIGDATA}"
        " --res {AADR_WORK}/res --smartpca {AADR_WORK}/smartpca --at2 {AADR_WORK}/at2 --panels {AADR_WORK}/panels"
        " --diag {input.diag} {STYLE_ARGS} --out {FIGDATA_PH} > {log} 2>&1"


rule compare_pseudohaploid:
    """Fig S7 table: agreement of PCs, F_ST and F2 between Fig 6 and the pseudo-haploid version."""
    input:
        FIGDATA_PH_FILES,
        FIGDATA + "/anc_biplot_v66.csv", FIGDATA + "/anc_f2_v66.csv",
        FIGDATA + "/ancient_pcstrip.csv", FIGDATA + "/v66_fst_pc_units.csv",
    output: FIGDATA_PH + "/pseudohaploid_comparison.csv"
    log: LOGS + "/aadr_pseudohaploid_compare.log"
    shell: "python {SCRIPTS}/pseudohaploid_compare.py {FIGDATA} {FIGDATA_PH} {output} > {log} 2>&1"


rule outgroup_f3_mds:
    """Fig S9: outgroup f3(Mbuti; i, j) between all individuals of the ancient panel; classical MDS on 1 - f3."""
    input:
        AADR_WORK + "/panels/ancx_v66.geno",
        AADR_WORK + "/res/ancx_v66_het.csv",
        FIGDATA + "/anc_biplot_v66.csv",
        AADR_FILES,
    output:
        mds=AADR_WORK + "/f3mds/ancx_f3_mds.csv",
        f3=AADR_WORK + "/f3mds/ancx_ind_outgroup_f3_mbuti.npz",
    log: LOGS + "/aadr_f3_mds.log"
    resources: mem_mb=16000, runtime=60
    shell: "python {SCRIPTS}/ancient_f3_mds.py {AADR_DIR} {AADR_WORK}/panels {AADR_WORK}/res {FIGDATA} {AADR_WORK}/f3mds > {log} 2>&1"
