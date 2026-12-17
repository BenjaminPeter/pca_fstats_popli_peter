# Stage aadr: AADR v66.p1 Human Origins release -> three panels (present-day West Eurasia, worldwide, West Eurasia + 795 ancient individuals),
# individual- and population-level hcPCA / PPCA, smartpca, ADMIXTOOLS 2 on pairwise-complete site sets, variance shares, figure tables.
AIN = config["aadr"]["input_dir"]
AW = W + "/aadr"
RESA = os.path.join(workflow.basedir, "..", "resources", "aadr")
PANELS_HO = ["we_v66", "world_v66", "ancx_v66"]

rule aadr_panels:
    """panel membership and EIGENSTRAT panels (autosomal SNPs polymorphic in each panel)"""
    input: multiext(AIN + "/", "HO.ind", "HO.anno", "HO.snp", "v66.p1_HO.geno")
    output: expand(AW + "/panels/{p}.{e}", p=PANELS_HO, e=["geno", "snp", "ind", "panel_table.csv"]), AW + "/panels/summary_ancx.csv"
    log: AW + "/logs/panels.log"
    resources: mem_mb = 20000, runtime = 120
    shell: "python {SC}/build_panels_v66.py {AIN} {RESA} {AW}/panels > {log} 2>&1"

PH_PANELS = {"ancxph_v66": "ancx_v66", "weph_v66": "we_v66"}   # present-day individuals made pseudo-haploid (robustness check) -> source panel

rule aadr_pseudohaploid_panel:
    """robustness check: the ancient panel (and its present-day reference panel) with every present-day individual made pseudo-haploid
    (one random allele per heterozygous call); ancient individuals and SNP set unchanged"""
    input: lambda w: multiext(AW + "/panels/" + PH_PANELS[w.panel], ".geno", ".snp", ".ind", ".panel_table.csv"), snp = AIN + "/HO.snp"
    output: multiext(AW + "/panels/{panel}", ".geno", ".snp", ".ind", ".panel_table.csv")
    wildcard_constraints: panel = "ancxph_v66|weph_v66"
    params: seed = seed("pseudohaploid_present_day"), src = lambda w: PH_PANELS[w.panel]
    log: AW + "/logs/pseudohaploid_{panel}.log"
    resources: mem_mb = 8000, runtime = 60
    shell: "python {SC}/pseudohaploidize_panel.py {AW}/panels {params.src} {wildcards.panel} {input.snp} {params.seed} > {log} 2>&1"

rule aadr_analysis:
    """individual-level hcPCA (pairwise; group heterozygosity), PPCA, population-level hcPCA, population F2 at several q"""
    input: multiext(AW + "/panels/{panel}", ".geno", ".snp", ".ind"), SC + "/ho_v66_analysis.py", SC + "/em_panel.py"
    output: multiext(AW + "/res/{panel}", "_pcs.csv", "_eig.npz", "_het.csv", "_popF2.csv")
    log: AW + "/logs/analysis_{panel}.log"
    threads: 4
    resources: mem_mb = 24000, runtime = 1440
    shell: "python {SC}/ho_v66_analysis.py {AW}/panels {wildcards.panel} {AW}/res/{wildcards.panel} > {log} 2>&1"

rule aadr_group_diag:
    """group-based heterozygosity correction of the ancient panel"""
    input: AW + "/panels/{panel}.geno", AW + "/res/{panel}_het.csv", AW + "/res/{panel}_eig.npz"
    output: AW + "/res/{panel}_diag.csv"
    wildcard_constraints: panel = "ancx_v66|ancxph_v66"
    log: AW + "/logs/group_diag_{panel}.log"
    resources: mem_mb = 12000, runtime = 60
    shell: "python {SC}/group_diag.py {AW}/panels {wildcards.panel} {AW}/res {output} > {log} 2>&1"

rule aadr_smartpca:
    """smartpca (EIGENSOFT 9.0.0), numoutlieriter 0; ancient panel: present-day individuals fitted, ancient individuals projected (lsqproject)"""
    input: multiext(AW + "/panels/{panel}", ".geno", ".snp", ".ind")
    output: AW + "/smartpca/{panel}.evec", AW + "/smartpca/{panel}.eval"
    params: d = AW + "/smartpca", poplist = RESA + "/we_v66.poplist"
    log: AW + "/logs/smartpca_{panel}.log"
    threads: 4
    resources: mem_mb = 16000, runtime = 240
    run:
        par = [f"genotypename: {AW}/panels/{wildcards.panel}.geno", f"snpname: {AW}/panels/{wildcards.panel}.snp",
               f"indivname: {AW}/panels/{wildcards.panel}.ind", f"evecoutname: {output[0]}", f"evaloutname: {output[1]}",
               "numoutevec: 10", "numoutlieriter: 0", f"numthreads: {threads}"]
        if wildcards.panel in ("ancx_v66", "ancxph_v66"): par += [f"poplistname: {params.poplist}", "lsqproject: YES"]
        os.makedirs(params.d, exist_ok=True); pf = f"{params.d}/{wildcards.panel}.par"
        open(pf, "w").write("\n".join(par) + "\n")
        shell("smartpca -p {pf} > {log} 2>&1")

rule aadr_at2:
    """ADMIXTOOLS 2 (2.0.10) population F2 on pairwise-complete site sets (>= 2 observed alleles in both groups)"""
    input: multiext(AW + "/panels/{panel}", ".geno", ".snp", ".ind")
    output: AW + "/at2/{panel}_at2pw_f2.csv"
    log: AW + "/logs/at2_{panel}.log"
    resources: at2 = 1, mem_mb = 24000, runtime = 240
    shell: "Rscript {SC}/v66_at2_pairwise.R {AW}/panels {wildcards.panel} {AW}/at2 > {log} 2>&1"

AFD = [AW + "/figdata/" + f for f in ["modern_biplot.csv", "world_biplot_v66.csv", "anc_biplot_v66.csv", "modern_f2_v66.csv", "world_f2_v66.csv",
       "anc_f2_v66.csv", "modern_pcstrip.csv", "ancient_pcstrip.csv", "ancS_pcs.csv", "ancS_keys.csv", "v66_fst_variance_summary.csv", "v66_fst_pc_units.csv"]]

rule aadr_figdata:
    """tables plotted in Figs 5-6 and Supplementary Figs S4-S8; variance summary and per-PC contributions"""
    input:
        expand(AW + "/res/{p}_{f}", p=PANELS_HO, f=["pcs.csv", "eig.npz", "het.csv", "popF2.csv"]),
        expand(AW + "/smartpca/{p}.{e}", p=PANELS_HO, e=["evec", "eval"]),
        expand(AW + "/at2/{p}_at2pw_f2.csv", p=PANELS_HO),
        AW + "/panels/summary_ancx.csv", AW + "/panels/ancx_v66.panel_table.csv",
        diag = AW + "/res/ancx_v66_diag.csv", signs = RESA + "/plot_signs.csv"
    output: AFD
    log: AW + "/logs/figdata.log"
    shell: "python {SC}/aadr_figdata.py --res {AW}/res --smartpca {AW}/smartpca --at2 {AW}/at2 --panels {AW}/panels --diag {input.diag} --world_regions {RESA}/world_regions.csv --keys {RESA}/ancS_keys.csv --orientation {RESA}/biplot_orientation.csv --plot_signs {RESA}/plot_signs.csv --out {AW}/figdata > {log} 2>&1"

rule aadr_f3_mds:
    """outgroup f3(Mbuti; i, j) between all individuals of the ancient panel and classical MDS on 1 - f3 (Supplementary figure)"""
    input: AW + "/panels/ancx_v66.geno", AW + "/res/ancx_v66_het.csv", AW + "/figdata/anc_biplot_v66.csv", multiext(AIN + "/", "HO.ind", "HO.anno", "HO.snp", "v66.p1_HO.geno")
    output: AW + "/f3mds/ancx_f3_mds.csv", AW + "/f3mds/ancx_ind_outgroup_f3_mbuti.npz"
    log: AW + "/logs/f3_mds.log"
    resources: mem_mb = 16000, runtime = 60
    shell: "python {SC}/ancient_f3_mds.py {AIN} {AW}/panels {AW}/res {AW}/figdata {AW}/f3mds > {log} 2>&1"

# ------------------------------------------------------------------ robustness check: present-day individuals pseudo-haploid
AFD_PH = [AW + "/figdata_ph/" + f for f in ["anc_biplot_v66.csv", "anc_f2_v66.csv", "ancient_pcstrip.csv", "v66_fst_variance_summary.csv", "v66_fst_pc_units.csv"]]

rule reference_trace:
    """Only the smartpca scale is needed for the pseudo-haploid reference."""
    input: multiext(AW + "/panels/weph_v66", ".geno", ".snp", ".ind")
    output: AW + "/res/weph_v66_trace.npy"
    resources: mem_mb = 4000, runtime = 60
    shell: "python {SC}/reference_trace.py {AW}/panels weph_v66 {output}"

rule aadr_figdata_pseudohaploid:
    """Fig 6 tables for the ancient panel with pseudo-haploid present-day individuals (smartpca fitted on the pseudo-haploid present-day panel);
    PC signs aligned to the published panel"""
    input:
        expand(AW + "/res/{p}_{f}", p=["ancxph_v66"], f=["pcs.csv", "eig.npz", "het.csv", "popF2.csv"]),
        AW + "/res/weph_v66_trace.npy",
        expand(AW + "/smartpca/{p}.{e}", p=["ancxph_v66"], e=["evec", "eval"]),
        AW + "/at2/ancxph_v66_at2pw_f2.csv", AW + "/panels/summary_ancx.csv", AW + "/panels/ancxph_v66.panel_table.csv",
        diag = AW + "/res/ancxph_v66_diag.csv", signs = RESA + "/plot_signs.csv", align = AW + "/figdata/anc_biplot_v66.csv"
    output: AFD_PH
    log: AW + "/logs/figdata_ph.log"
    shell: "python {SC}/aadr_figdata.py --ancient_only --anc ancxph_v66 --ref weph_v66 --align {AW}/figdata --res {AW}/res --smartpca {AW}/smartpca --at2 {AW}/at2 --panels {AW}/panels --diag {input.diag} --world_regions {RESA}/world_regions.csv --keys {RESA}/ancS_keys.csv --orientation {RESA}/biplot_orientation.csv --plot_signs {RESA}/plot_signs.csv --out {AW}/figdata_ph > {log} 2>&1"

rule aadr_pseudohaploid_compare:
    """published ancient panel vs the same panel with pseudo-haploid present-day individuals: agreement of PCs (per method, 10 PCs), F_ST,
    F2 fit to ADMIXTOOLS 2"""
    input: AFD_PH, AW + "/figdata/anc_biplot_v66.csv", AW + "/figdata/anc_f2_v66.csv", AW + "/figdata/ancient_pcstrip.csv", AW + "/figdata/v66_fst_pc_units.csv"
    output: AW + "/figdata_ph/pseudohaploid_comparison.csv"
    log: AW + "/logs/pseudohaploid_compare.log"
    shell: "python {SC}/pseudohaploid_compare.py {AW}/figdata {AW}/figdata_ph {output} > {log} 2>&1"
