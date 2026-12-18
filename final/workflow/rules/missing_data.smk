# Ten-population model with missing data (Fig 3, Supplementary Fig. S2).
# Pairwise-complete hcPCA and PPCA, PPCA-EM and hcPCA-EM (observed-site-corrected covariance), ADMIXTOOLS 2.
Q_LIST_MISSING = ",".join(str(x) for x in config["q_list_missing"])


def masked(sp, mu, run, scen):
    return eigenstrat(masked_prefix(sp, mu, run, scen))


rule estimate_missing_f2:
    """Fig 3: F2(X1, X4) against the number of PCs with missing data (scenario {scen}); EM refitted at every rank."""
    input: lambda w: masked(w.sp, FOCAL_MIG, w.run, w.scen)
    output: WORK + "/est/sp{sp}/mu" + FOCAL_MIG + "/run{run}/missing_f2_{scen}.csv"
    params: prefix=lambda w: masked_prefix(w.sp, FOCAL_MIG, w.run, w.scen)
    resources: mem_mb=1000, runtime=30
    conda: "../envs/environment.yml"
    shell:
        "python {SCRIPTS}/est_missing_f2.py {params.prefix} {output} {wildcards.run} {wildcards.scen}"
        " {Q_LIST_MISSING} {EM[max_iters]} {EM[tol]}"


rule admixtools2_missing_f2:
    """Fig 3 reference: ADMIXTOOLS 2 F2(X1, X4) with missing data, on the SNPs observed in both individuals."""
    input: lambda w: masked(w.sp, FOCAL_MIG, w.run, w.scen)
    output: WORK + "/est/sp{sp}/mu" + FOCAL_MIG + "/run{run}/at2_f2_missing_{scen}.csv"
    params: prefix=lambda w: masked_prefix(w.sp, FOCAL_MIG, w.run, w.scen)
    resources: at2=1, mem_mb=10000, runtime=30
    conda: "../envs/environment.yml"
    shell: "Rscript {SCRIPTS}/at2_f2_missing.R {params.prefix} {output}"


rule estimate_missing_f4:
    """Fig S2: individual F4 tests with missing data (scenario {scen}); block-jackknife standard errors."""
    input:
        eigenstrat(sim_dir(MAIN_SCALING, "{mu}", "{run}") + "/eigen"),
        lambda w: masked(MAIN_SCALING, w.mu, w.run, w.scen),
    output: WORK + "/est/sp" + MAIN_SCALING + "/mu{mu}/run{run}/missing_f4_{scen}.csv"
    params:
        complete=lambda w: sim_dir(MAIN_SCALING, w.mu, w.run) + "/eigen",
        masked=lambda w: masked_prefix(MAIN_SCALING, w.mu, w.run, w.scen),
    threads: 2
    resources: mem_mb=6000, runtime=60
    conda: "../envs/environment.yml"
    shell:
        "python {SCRIPTS}/est_missing_f4.py {params.complete} {params.masked} {wildcards.mu} {wildcards.run} {output}"
        " {EM[max_iters]} {EM[tol]}"


rule admixtools2_missing_f4:
    """Fig S2: ADMIXTOOLS 2 F4 tests with missing data (allsnps=TRUE)."""
    input: lambda w: masked(MAIN_SCALING, w.mu, w.run, w.scen)
    output: WORK + "/est/sp" + MAIN_SCALING + "/mu{mu}/run{run}/at2_missing_{scen}.csv"
    params: prefix=lambda w: masked_prefix(MAIN_SCALING, w.mu, w.run, w.scen)
    resources: at2=1, mem_mb=10000, runtime=30
    conda: "../envs/environment.yml"
    shell: "Rscript {SCRIPTS}/at2_missing.R {params.prefix} {wildcards.mu} {wildcards.run} {output}"


rule quartet_coverage:
    """Fig S2D: realized observed sites in the four target individuals, scenario B."""
    input: masked(MAIN_SCALING, "{mu}", "{run}", "B")
    output: WORK + "/est/sp" + MAIN_SCALING + "/mu{mu}/run{run}/coverage_B.csv"
    params: prefix=lambda w: masked_prefix(MAIN_SCALING, w.mu, w.run, "B")
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/quartet_coverage.py {params.prefix} {wildcards.mu} {wildcards.run} {output}"


# ------------------------------------------------------------------ tables over replicates
rule table_fig3:
    """Fig 3: F2(X1, X4) against the number of PCs at every time scaling (complete data, scenarios A and B)."""
    input:
        complete=[est_file(*rep, "complete/complete_f2curve.csv") for rep in REPS_FIG3],
        meta=[est_file(*rep, "complete/meta.csv") for rep in REPS_FIG3],
        missing=[est_file(*rep, f"missing_f2_{sc}.csv") for rep in REPS_FIG3 for sc in "AB"],
        at2_pop=[est_file(*rep, "at2_pop.csv") for rep in REPS_FIG3],
        at2_ind=[est_file(*rep, "at2_ind.csv") for rep in REPS_FIG3],
        at2_mm=[est_file(*rep, f"at2_f2_missing_{sc}.csv") for rep in REPS_FIG3 for sc in "AB"],
    output:
        data=TABLES + "/fig3_input.csv",
        ref=TABLES + "/fig3_reference.csv",
    params:
        sps=[int(rep[0]) for rep in REPS_FIG3],
        runs=[rep[2] for rep in REPS_FIG3],
    conda: "../envs/environment.yml"
    script: "../scripts/merge_depth.py"


rule table_figS2:
    """Fig S2: per-replicate F4, SE and Z of every method, joined with ADMIXTOOLS 2 and the complete-data reference."""
    input:
        f4=[est_file(*rep, f"missing_f4_{sc}.csv") for sc in "AB" for rep in REPS_F4_TESTS],
        at2=[est_file(*rep, f"at2_missing_{sc}.csv") for sc in "AB" for rep in REPS_F4_TESTS],
        rates=[est_file(*rep, "coverage_B.csv") for rep in REPS_F4_TESTS],
    output:
        inp=TABLES + "/figS2_f4_tests_input.csv",
        allf4=[TABLES + f"/missing_f4_{sc}_all_methods.csv" for sc in "AB"],
    conda: "../envs/environment.yml"
    script: "../scripts/merge_f4_tests.py"


rule table_coverage:
    """Fig S2D: F4 error against the realized coverage of the four target individuals (deciles and correlations)."""
    input: TABLES + "/figS2_f4_tests_input.csv"
    output:
        correlations=TABLES + "/figS2_coverage_correlations.csv",
        deciles=TABLES + "/figS2_coverage_deciles.csv",
    conda: "../envs/environment.yml"
    shell: "Rscript {SCRIPTS}/f4_coverage.R {input} {output.correlations} {output.deciles}"
