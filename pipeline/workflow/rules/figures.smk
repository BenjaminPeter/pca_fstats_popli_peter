# One rule per figure. Each writes results/figures/<name>.pdf and .png. Build a single figure by its short name,
# e.g. `snakemake fig3` or `snakemake figS2` (aliases at the end of this file).

def figure(name):
    return multiext(f"{FIGURES}/{name}", ".pdf", ".png")


# ------------------------------------------------------------------ simulations
rule plot_fig1:
    """Fig 1: covariance matrices and eigenvalues of one random admixture graph."""
    input: rules.fig1_matrices.output
    output: figure("fig1_framework")
    shell: "Rscript {SCRIPTS}/fig1.R {WORK}/panels/fig1 {FIGURES}/fig1_framework"


rule plot_fig2:
    """Fig 2: the ten-population model, its PCs (B-C) and F3 estimates against time scaling (D)."""
    input:
        ci=rules.table_fig2_f3.output.ci,
        pcs=rules.example_replicate_pcs.output.pcs,
        pct=rules.example_replicate_pcs.output.pct,
    output: figure("fig2_example_graph")
    shell: "Rscript {SCRIPTS}/fig2.R {input.ci} {WORK}/panels/fig2 {FIGURES}/fig2_example_graph"


rule plot_fig3:
    """Fig 3: F2(X1, X4) against the number of PCs with complete data (A-F), and F4 admixture tests with missing data (G-J)."""
    input:
        data=rules.table_fig3.output.data,
        ref=rules.table_fig3.output.ref,
        f4=WORK + "/panels/fig3_f4_missing_panels.rds",
    output: figure("fig3_f2_vs_pcs")
    shell: "Rscript {SCRIPTS}/fig_depth.R complete {input.data} {input.ref} {FIGURES}/fig3_f2_vs_pcs {Q} {input.f4}"


rule plot_fig4:
    """Fig 4: accuracy of F-statistics on random admixture graphs."""
    input: FIG4_TABLES
    output: figure("fig4_random_graphs")
    shell: "Rscript {SCRIPTS}/fig_graphs.R {TABLES} {FIGURES}/fig4_random_graphs"


rule plot_figS1:
    """Fig S1: PCs of the example replicate for every method."""
    input: rules.example_replicate_pcs.output.pcs, rules.example_replicate_pcs.output.pct
    output: figure("figS1_pcs_methods")
    shell: "Rscript {SCRIPTS}/figS_pcs_methods.R {WORK}/panels/fig2 {FIGURES}/figS1_pcs_methods"


rule f4_missing_panels:
    """Panels and tables of the F4 admixture tests with missing data (Fig 3G-J)."""
    input:
        data=rules.table_figS2.output.inp,
        deciles=rules.table_coverage.output.deciles,
    output:
        rds=WORK + "/panels/fig3_f4_missing_panels.rds",
        tables=[TABLES + f"/figS2_f4_tests_{f}.csv" for f in ["panelA_per_run", "panelBC_rates", "summary_by_method", "panelD_individuals", "panelD_bins"]],
    shell:
        "Rscript {SCRIPTS}/figS_f4_tests.R {input.data} {output.rds} {TABLES} figS2_f4_tests"
        " {input.deciles}"


rule plot_figS2:
    """Fig S2: F2(X1, X4) against the number of PCs with missing data, scenarios A and B."""
    input:
        data=rules.table_fig3.output.data,
        ref=rules.table_fig3.output.ref,
    output: figure("figS2_f2_missing")
    shell: "Rscript {SCRIPTS}/fig_depth.R missing {input.data} {input.ref} {FIGURES}/figS2_f2_missing {Q}"


rule plot_figS3:
    """Fig S3: Fig 4B-C split by the number of admixture pulses."""
    input: FIGS3_TABLES
    output: figure("figS3_graphs_by_pulse")
    shell: "Rscript {SCRIPTS}/figS_graphs_by_pulse.R {TABLES} {FIGURES}/figS3_graphs_by_pulse"


# ------------------------------------------------------------------ Human Origins
# The R scripts read their tables from the current folder, so each rule changes into the figure-data folder first.
HUMAN_ORIGINS_FIGURES = {
    "fig5_aadr_modern": "ho_fig.R modern",               # Fig 5: present-day West Eurasia
    "fig6_aadr_ancient": "ho_fig.R ancient",             # Fig 6: West Eurasia + ancient individuals
    "figS4_aadr_modern_pcs": "ho_pc_strips.R modern",    # Fig S4: PCs 1-10, present-day West Eurasia
    "figS5_aadr_world": "ho_fig.R world",                # Fig S5: worldwide panel
    "figS6_aadr_ancient_pcs": "ho_pc_strips.R ancient",  # Fig S6: PCs 1-10, ancient panel
    "figS8_aadr_ancient_biplots": "ancS_fig.R",          # Fig S8: ancient biplots by group
}

rule plot_human_origins:
    """Figs 5, 6, S4, S5, S6 and S8 from the Human Origins figure tables."""
    input: FIGDATA_FILES
    output: figure("{hofig}")
    wildcard_constraints: hofig="|".join(HUMAN_ORIGINS_FIGURES)
    params: command=lambda w: HUMAN_ORIGINS_FIGURES[w.hofig]
    shell: "cd {FIGDATA} && Rscript {SCRIPTS}/{params.command} {FIGURES}/{wildcards.hofig}"


rule plot_figS7:
    """Fig S7: Fig 6 with pseudo-haploid present-day individuals; comparison table."""
    input:
        FIGDATA_PH_FILES,
        comparison=rules.compare_pseudohaploid.output[0],
    output:
        figure("figS7_aadr_ancient_pseudohaploid"),
        table=TABLES + "/aadr_pseudohaploid_comparison.csv",
    shell:
        "cd {FIGDATA_PH} && Rscript {SCRIPTS}/ho_fig.R ancient {FIGURES}/figS7_aadr_ancient_pseudohaploid"
        " && cp {input.comparison} {output.table}"


rule plot_figS9:
    """Fig S9: MDS of outgroup f3 between individuals of the ancient panel, drawn with the group symbols of Fig S8."""
    input:
        rules.outgroup_f3_mds.output,
        symbols=FIGDATA + "/ancS_keys.csv",   # group colours and symbols of Fig S8
    output:
        figure("figS9_ancient_f3_mds"),
        mds=TABLES + "/aadr_ancx_f3_mds.csv",
        f3=TABLES + "/aadr_ancx_ind_outgroup_f3_mbuti.npz",
    shell:
        "Rscript {SCRIPTS}/figS_ancient_f3_mds.R {input[0]} {input.symbols} {FIGURES}/figS9_ancient_f3_mds"
        " && cp {input[0]} {output.mds} && cp {input[1]} {output.f3}"


# ------------------------------------------------------------------ tables
rule tableS1:
    """Table S1: all groups of the West Eurasian, worldwide and ancient Human Origins panels."""
    input:
        expand(AADR_WORK + "/panels/{p}.panel_table.csv", p=PANELS),
        anno=AADR_DIR + "/HO.anno",
    output:
        csv=TABLES + "/tableS1_populations.csv",
        tex=TABLES + "/tableS1_populations.tex",
    shell: "python {SCRIPTS}/table_populations.py {AADR_WORK}/panels {input.anno} {output.csv} {output.tex}"


rule tables_human_origins:
    """Copy the Human Origins figure tables and variance summaries into results/tables/aadr."""
    input: FIGDATA_FILES
    output: directory(TABLES + "/aadr")
    shell: "mkdir -p {output} && cp {input} {output}/"


# ------------------------------------------------------------------ short names: `snakemake fig3`, `snakemake figS2`, ...
FIGURE_NAMES = {
    "fig1": "fig1_framework", "fig2": "fig2_example_graph", "fig3": "fig3_f2_vs_pcs", "fig4": "fig4_random_graphs",
    "figS1": "figS1_pcs_methods", "figS2": "figS2_f2_missing", "figS3": "figS3_graphs_by_pulse",
}
if AADR_ON:
    FIGURE_NAMES.update({
        "fig5": "fig5_aadr_modern", "fig6": "fig6_aadr_ancient", "figS4": "figS4_aadr_modern_pcs", "figS5": "figS5_aadr_world",
        "figS6": "figS6_aadr_ancient_pcs", "figS7": "figS7_aadr_ancient_pseudohaploid", "figS8": "figS8_aadr_ancient_biplots",
        "figS9": "figS9_ancient_f3_mds",
    })

for _short, _name in FIGURE_NAMES.items():
    rule:
        name: _short
        input: figure(_name)
