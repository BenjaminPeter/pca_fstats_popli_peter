# Stage numbers: every value quoted in the text, with the file it comes from.
rule numbers:
    input:
        div = OUT + "/tables/fig2_panelD_rmse_ci.csv", fig2 = W + "/panels/fig2/fig2_fstats.csv",
        fig3 = OUT + "/tables/fig3_input.csv", fig3_ref = OUT + "/tables/fig3_reference.csv",
        equality = OUT + "/tables/equality_hcpca_vs_admixtools2.csv", ploidy = OUT + "/tables/ploidy_inference_check.csv",
        f4rates = OUT + "/tables/figS2_f4_tests_panelBC_rates.csv", f4sum = OUT + "/tables/figS2_f4_tests_summary_by_method.csv",
        allf4 = OUT + "/tables/missing_f4_B_all_methods.csv", quartet = OUT + "/tables/hcpca_quartet_B_per_run.csv", f4in = OUT + "/tables/figS2_f4_tests_input.csv",
        gB = OUT + "/tables/fig5_data_B_pooled.csv", gq = OUT + "/tables/graphs_qedge.csv",
        f2_modern = FD + "/modern_f2_v66.csv" if AADR_ON else [], f2_world = FD + "/world_f2_v66.csv" if AADR_ON else [],
        f2_anc = FD + "/anc_f2_v66.csv" if AADR_ON else [], fst = FD + "/v66_fst_variance_summary.csv" if AADR_ON else [],
        units = FD + "/v66_fst_pc_units.csv" if AADR_ON else [],
        f3mds = OUT + "/tables/aadr_ancx_f3_mds.csv" if AADR_ON else []
    output: OUT + "/numbers.csv"
    params: profile = config["profile"], q = Q, fig2dir = W + "/panels/fig2", aadr = AADR_ON, em_max = EM["max_iters"]
    script: "../scripts/make_numbers.py"
