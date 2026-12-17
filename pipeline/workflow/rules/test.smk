# Stage test: missing-data F4 tests (Supplementary Fig. S2), random-graph calibration (Fig 4), merges over replicates.
rule quartet_coverage:
    """Realized observed sites in the four target individuals in scenario B."""
    input: MASK(SP0, "{mu}", "{run}", "B")
    output: W + "/est/sp" + str(SP0) + "/mu{mu}/run{run}/coverage_B.csv"
    params: pre = lambda w: MPRE(SP0, w.mu, w.run, "B")
    shell: "python {SC}/quartet_coverage.py {params.pre} {wildcards.mu} {wildcards.run} {output}"

rule compare_coverage:
    input: OUT + "/tables/figS2_f4_tests_input.csv"
    output: OUT + "/tables/figS2_coverage_correlations.csv", OUT + "/tables/figS2_coverage_deciles.csv"
    shell: "Rscript {SC}/f4_coverage.R {input} {output}"

rule merge_f4_tests:
    """Supplementary Fig. S2 inputs (scenarios A and B): per-replicate F4, SE, Z for the methods shown, joined with ADMIXTOOLS 2 and the complete-data reference"""
    input:
        f4 = [EF(sp, mu, r, f"missing_f4_{sc}.csv") for sc in "AB" for sp, mu, r in MAIN],
        at2 = [EF(sp, mu, r, f"at2_missing_{sc}.csv") for sc in "AB" for sp, mu, r in MAIN],
        rates = [EF(sp, mu, r, "coverage_B.csv") for sp, mu, r in MAIN]
    output: inp = OUT + "/tables/figS2_f4_tests_input.csv", allf4 = [OUT + f"/tables/missing_f4_{sc}_all_methods.csv" for sc in "AB"]
    conda: "../envs/environment.yml"
    script: "../scripts/merge_fig4.py"

rule at2_graph:
    input: multiext(W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/eigen", ".geno", ".ind", ".snp")
    output: W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/adm/f2mat_A.csv"
    params: pre = lambda w: gdir(w.depth, w.k, w.gid, w.rid) + "/eigen", out = lambda w: gdir(w.depth, w.k, w.gid, w.rid) + "/adm"
    resources: at2 = 1, mem_mb = 4000, runtime = 20
    conda: "../envs/environment.yml"
    shell: "Rscript {SC}/at2_graph.R {params.pre} {params.out}"

rule graph_estimate:
    """Fig 4 B-C per-replicate errors and PC sweep"""
    input:
        multiext(W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/eigen", ".geno", ".ind", ".snp"),
        W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/truth_f2.csv",
        W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/adm/f2mat_A.csv"
    output: expand(W + "/graphs/depth{{depth}}/k{{k}}/g{{gid}}/run{{rid}}/res_{f}.csv", f=["metrics", "qsweep"])
    params: d = lambda w: gdir(w.depth, w.k, w.gid, w.rid), o = lambda w: gdir(w.depth, w.k, w.gid, w.rid) + "/res", q = GC["q"]
    resources: mem_mb = 2000, runtime = 10
    conda: "../envs/environment.yml"
    shell: "python {SC}/graph_estimate.py {params.d} {params.o} {wildcards.depth} {wildcards.k} {wildcards.gid} {wildcards.rid} {params.q}"

rule merge_graphs:
    input:
        graphs = W + "/graphs/graphs.json",
        metrics = [gdir(*x) + "/res_metrics.csv" for x in GRAPH_REPS],
        qsweep = [gdir(*x) + "/res_qsweep.csv" for x in GRAPH_REPS]
    output: expand(OUT + "/tables/fig5_data_{f}.csv", f=["A_segments", "A_leaves", "A_pulses", "B_pooled", "C_error_vs_q"]),
            OUT + "/tables/graphs_metrics_per_replicate.csv", OUT + "/tables/graphs_qedge.csv",
            [OUT + "/tables/graphs_by_pulse_" + f + ".csv" for f in ["B", "C", "qedge"]]
    params: out = OUT + "/tables/", q = GC["q"]
    conda: "../envs/environment.yml"
    script: "../scripts/merge_graphs.py"

rule merge_depth:
    """Fig 3: F2(X1,X4) against the number of PCs at every time scaling (complete data, scenarios A and B); ADMIXTOOLS 2 extract_f2 maxmiss=1"""
    input:
        complete = [EF(s, m, r, "complete/complete_f2curve.csv") for s, m, r in DEPTH],
        meta = [EF(s, m, r, "complete/meta.csv") for s, m, r in DEPTH],
        missing = [EF(s, m, r, "missing_f2_%s.csv" % c) for s, m, r in DEPTH for c in "AB"],
        at2_pop = [EF(s, m, r, "at2_pop.csv") for s, m, r in DEPTH], at2_ind = [EF(s, m, r, "at2_ind.csv") for s, m, r in DEPTH],
        at2_mm = [EF(s, m, r, "at2_f2_missing_%s.csv" % c) for s, m, r in DEPTH for c in "AB"]
    output: data = OUT + "/tables/fig3_input.csv", ref = OUT + "/tables/fig3_reference.csv"
    params: sps = [int(s) for s, m, r in DEPTH], runs = [r for s, m, r in DEPTH]
    conda: "../envs/environment.yml"
    script: "../scripts/merge_depth.py"

rule merge_divergence:
    """Fig 2D: mean F3 estimates with bootstrap intervals over replicates"""
    input:
        div = [EF(s, m, r, "complete/complete_divergence.csv") for s, m, r in DIV],
        meta = [EF(s, m, r, "complete/meta.csv") for s, m, r in DIV],
        at2_ind = [EF(s, m, r, "at2_ind.csv") for s, m, r in DIV],
        at2_pop = [EF(s, m, r, "at2_pop.csv") for s, m, r in DIV],
        f3y = [EF(s, m, r, "f3y.csv") for s, m, r in DIV],
        truey = [W + f"/sim/sp{s}/mu{m}/run{r}/true_f3y.csv" for s, m, r in DIV],
        at2y_ind = [EF(s, m, r, "at2y_ind.csv") for s, m, r in DIV],
        at2y_pop = [EF(s, m, r, "at2y_pop.csv") for s, m, r in DIV]
    output: raw = OUT + "/tables/divergence_raw.csv", ci = OUT + "/tables/fig2_panelD_rmse_ci.csv"
    params: mul = MUL, sps = [int(s) for s, m, r in DIV], runs = [r for s, m, r in DIV], seed = seed("fig2_bootstrap"), nboot = config["figures"]["bootstrap_resamples_fig2"]
    conda: "../envs/environment.yml"
    script: "../scripts/merge_divergence.py"

rule equality_table:
    """exact identity, hcPCA (all PCs) = ADMIXTOOLS 2, over the complete-data replicates"""
    input: [EF(sp, mu, r, "equality.csv") for sp, mu, r in COMPLETE]
    output: OUT + "/tables/equality_hcpca_vs_admixtools2.csv"
    conda: "../envs/environment.yml"
    script: "../scripts/concat_csv.py"

rule ploidy_check:
    """ADMIXTOOLS 2 default ploidy inference: diploid individuals without a heterozygote in the first 1,000 SNPs"""
    input: [INP(SP0, mu, r) for mu in MUS for r in RUNS_PL]
    output: OUT + "/tables/ploidy_inference_check.csv"
    params: pre = [sim(SP0, mu, r) + "/eigen" for mu in MUS for r in RUNS_PL]
    conda: "../envs/environment.yml"
    shell: "python {SC}/ploidy_check.py {output} {params.pre}"
