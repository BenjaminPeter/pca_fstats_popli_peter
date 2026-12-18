# Stage figures: main Figs 1-6, Supplementary Figs S1-S10, the ancient-groups table. Figures go to OUT/figures, tables to OUT/tables.
FD = W + "/aadr/figdata"

rule fig1:
    input: W + "/panels/fig1/fig1_cov_5pop.csv", W + "/panels/fig1/fig1_eigenvalues_common_scale.csv"
    output: multiext(FIGD + "/fig1_framework", ".pdf", ".png")
    shell: "Rscript {SC}/fig1.R {W}/panels/fig1 {FIGD}/fig1_framework"

rule fig2:
    input: ci = OUT + "/tables/fig2_panelD_rmse_ci.csv", pcs = W + "/panels/fig2/fig2_pcs_all_methods.csv", pct = W + "/panels/fig2/fig2_pct_all_methods.csv"
    output: multiext(FIGD + "/fig2_example_graph", ".pdf", ".png")
    shell: "Rscript {SC}/fig2.R {input.ci} {W}/panels/fig2 {FIGD}/fig2_example_graph"

rule fig3:
    input: data = OUT + "/tables/fig3_input.csv", ref = OUT + "/tables/fig3_reference.csv"
    output: multiext(FIGD + "/fig3_f2_vs_pcs", ".pdf", ".png")
    shell: "Rscript {SC}/fig_depth.R combined {input.data} {input.ref} {FIGD}/fig3_f2_vs_pcs {Q}"

rule fig4:
    input: [OUT + "/tables/" + f + ".csv" for f in ["fig5_data_A_segments", "fig5_data_A_leaves", "fig5_data_A_pulses", "fig5_data_B_pooled", "fig5_data_C_error_vs_q", "graphs_qedge"]]
    output: multiext(FIGD + "/fig4_random_graphs", ".pdf", ".png")
    shell: "Rscript {SC}/fig_graphs.R {OUT}/tables {FIGD}/fig4_random_graphs"

rule figS_graphs_by_pulse:
    """Supplementary figure: Fig 4 B-C split by the number of admixture pulses"""
    input: [OUT + "/tables/graphs_by_pulse_" + f + ".csv" for f in ["B", "C", "qedge"]]
    output: multiext(FIGD + "/figS3_graphs_by_pulse", ".pdf", ".png")
    shell: "Rscript {SC}/figS_graphs_by_pulse.R {OUT}/tables {FIGD}/figS3_graphs_by_pulse"

rule figS1:
    input: W + "/panels/fig2/fig2_pcs_all_methods.csv", W + "/panels/fig2/fig2_pct_all_methods.csv"
    output: multiext(FIGD + "/figS1_pcs_methods", ".pdf", ".png")
    shell: "Rscript {SC}/figS_pcs_methods.R {W}/panels/fig2 {FIGD}/figS1_pcs_methods"

rule figS2:
    input: data = OUT + "/tables/figS2_f4_tests_input.csv", deciles = OUT + "/tables/figS2_coverage_deciles.csv"
    output: multiext(FIGD + "/figS2_f4_missing_tests", ".pdf", ".png"), multiext(FIGD + "/figS10_missingness", ".pdf", ".png"), [OUT + "/tables/figS2_f4_tests_" + f + ".csv" for f in ["panelA_per_run", "panelBC_rates", "summary_by_method", "panelD_individuals", "panelD_bins"]]
    shell: "Rscript {SC}/figS_f4_tests.R {input.data} {FIGD}/figS2_f4_missing_tests {OUT}/tables figS2_f4_tests {input.deciles} {FIGD}/figS10_missingness"

HOFIG = {"fig5_aadr_modern": "ho_fig.R modern", "fig6_aadr_ancient": "ho_fig.R ancient", "figS5_aadr_world": "ho_fig.R world", "figS4_aadr_modern_pcs": "ho_pc_strips.R modern", "figS6_aadr_ancient_pcs": "ho_pc_strips.R ancient", "figS8_aadr_ancient_biplots": "ancS_fig.R"}
rule aadr_figure:
    input: rules.aadr_figdata.output
    output: multiext(FIGD + "/{hofig}", ".pdf", ".png")
    wildcard_constraints: hofig = "|".join(HOFIG)
    params: cmd = lambda w: HOFIG[w.hofig]
    shell: "cd {FD} && Rscript {SC}/{params.cmd} {FIGD}/{wildcards.hofig}"

rule figS_aadr_pseudohaploid:
    """Supplementary figure: Fig 6 with every present-day individual made pseudo-haploid; comparison table with the published panel"""
    input: rules.aadr_figdata_pseudohaploid.output, cmp = W + "/aadr/figdata_ph/pseudohaploid_comparison.csv"
    output: multiext(FIGD + "/figS7_aadr_ancient_pseudohaploid", ".pdf", ".png"), tab = OUT + "/tables/aadr_pseudohaploid_comparison.csv"
    shell: "cd {W}/aadr/figdata_ph && Rscript {SC}/ho_fig.R ancient {FIGD}/figS7_aadr_ancient_pseudohaploid && cp {input.cmp} {output.tab}"

rule figS_ancient_f3_mds:
    input: W + "/aadr/f3mds/ancx_f3_mds.csv"
    output: multiext(FIGD + "/figS9_ancient_f3_mds", ".pdf", ".png"), tab = OUT + "/tables/aadr_ancx_f3_mds.csv", f3 = OUT + "/tables/aadr_ancx_ind_outgroup_f3_mbuti.npz"
    shell: "Rscript {SC}/figS_ancient_f3_mds.R {input} {FIGD}/figS9_ancient_f3_mds && cp {input} {output.tab} && cp {W}/aadr/f3mds/ancx_ind_outgroup_f3_mbuti.npz {output.f3}"

rule table_populations:
    """Supplementary Table S1: all groups of the West Eurasian, worldwide and ancient Human Origins panels"""
    input: expand(W + "/aadr/panels/{p}.panel_table.csv", p=["we_v66", "world_v66", "ancx_v66"]), anno = AIN + "/HO.anno", sc = SC + "/table_populations.py"
    output: csv = OUT + "/tables/tableS1_populations.csv", tex = OUT + "/tables/tableS1_populations.tex"
    shell: "python {SC}/table_populations.py {W}/aadr/panels {input.anno} {output.csv} {output.tex}"

rule aadr_tables:
    """copy the AADR figure tables and variance summaries into the results folder"""
    input: rules.aadr_figdata.output
    output: directory(OUT + "/tables/aadr")
    shell: "mkdir -p {output} && cp {input} {output}/"
