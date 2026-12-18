# Ten-population model, complete data: PCA-based and ADMIXTOOLS 2 estimates (Figs 2, 3, S1; hcPCA = ADMIXTOOLS 2 check).
# Classical PCA, PPCA (noise divisor M-q-1) and hcPCA; ADMIXTOOLS 2 version 2.0.10.
TRUTH_PER_SNP = TENPOP["mutation_rate"] * float(TENPOP["length"])   # truth per SNP = truth per bp x mutation rate x length / n_snps
Q_LIST = ",".join(str(x) for x in config["q_list"])


rule estimate_complete:
    """F2(X1, X4) against the number of PCs and the F3 statistics of Fig 2D, complete data."""
    input:
        eigenstrat(WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen"),
        truth=WORK + "/sim/sp{sp}/mu{mu}/run{run}/true_fstats.csv",
        f2=WORK + "/sim/sp{sp}/mu{mu}/run{run}/true_f2mat",
    output: expand(WORK + "/est/sp{{sp}}/mu{{mu}}/run{{run}}/complete/{f}.csv", f=["complete_f2curve", "complete_divergence", "meta"])
    params:
        prefix=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen",
        sim=WORK + "/sim/sp{sp}/mu{mu}/run{run}",
        out=WORK + "/est/sp{sp}/mu{mu}/run{run}/complete",
    resources: mem_mb=4000, runtime=20
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/est_complete.py {params.prefix} {params.sim} {params.out} {Q} {Q_LIST} --mul {TRUTH_PER_SNP}"


rule example_replicate_pcs:
    """PCs of the example replicate for every method (Fig 2B-C and Supplementary Fig. S1)."""
    input:
        eigenstrat(sim_dir(*EXAMPLE_REP) + "/eigen"),
        truth=sim_dir(*EXAMPLE_REP) + "/true_fstats.csv",
        f2=sim_dir(*EXAMPLE_REP) + "/true_f2mat",
    output:
        pcs=WORK + "/panels/fig2/fig2_pcs_all_methods.csv",
        pct=WORK + "/panels/fig2/fig2_pct_all_methods.csv",
        fstats=WORK + "/panels/fig2/fig2_fstats.csv",
    params:
        prefix=sim_dir(*EXAMPLE_REP) + "/eigen",
        sim=sim_dir(*EXAMPLE_REP),
        out=WORK + "/panels/fig2",
    resources: mem_mb=4000, runtime=20
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/est_complete.py {params.prefix} {params.sim} {params.out} {Q} {Q_LIST} --mul {TRUTH_PER_SNP} --fig2"


rule estimate_f3_x8:
    """F3(X8; X2, X3) at q PCs, classical PCA / PPCA / hcPCA, population and individual design (Fig 2D)."""
    input: eigenstrat(WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen")
    output: WORK + "/est/sp{sp}/mu{mu}/run{run}/f3y.csv"
    params: prefix=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen"
    resources: mem_mb=4000, runtime=20
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/est_f3y.py {params.prefix} {output} {Q}"


rule admixtools2_complete:
    """ADMIXTOOLS 2 F-statistics, complete data, population or individual design ({mode})."""
    input: eigenstrat(WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen")
    output: WORK + "/est/sp{sp}/mu{mu}/run{run}/at2_{mode}.csv"
    params: prefix=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen"
    resources: at2=1, mem_mb=lambda w: 10000 if w.mode == "ind" else 4000, runtime=30
    conda: "../envs/environment.yml"
    shell: "Rscript {SCRIPTS}/at2_complete.R {params.prefix} {wildcards.mode} {output}"


rule admixtools2_f3_x8:
    """ADMIXTOOLS 2 F3(X8; X2, X3), complete data (Fig 2D)."""
    input: eigenstrat(WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen")
    output: WORK + "/est/sp{sp}/mu{mu}/run{run}/at2y_{mode}.csv"
    params: prefix=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen"
    resources: at2=1, mem_mb=lambda w: 10000 if w.mode == "ind" else 4000, runtime=30
    conda: "../envs/environment.yml"
    shell: "Rscript {SCRIPTS}/at2_f3y.R {params.prefix} {wildcards.mode} {output}"


rule equality_check:
    """hcPCA with all PCs equals ADMIXTOOLS 2 (complete data; population and individual design)."""
    input:
        eigenstrat(WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen"),
        at2_pop=WORK + "/est/sp{sp}/mu{mu}/run{run}/at2_pop.csv",
        at2_ind=WORK + "/est/sp{sp}/mu{mu}/run{run}/at2_ind.csv",
    output: WORK + "/est/sp{sp}/mu{mu}/run{run}/equality.csv"
    params: prefix=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen"
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/check_equality.py {params.prefix} {input.at2_pop} {output} {wildcards.run} {input.at2_ind}"


# ------------------------------------------------------------------ tables over replicates
rule table_equality:
    """Table: hcPCA (all PCs) = ADMIXTOOLS 2 over the equality-check replicates."""
    input: [est_file(*rep, "equality.csv") for rep in REPS_EQUALITY]
    output: TABLES + "/equality_hcpca_vs_admixtools2.csv"
    conda: "../envs/environment.yml"
    script: "../scripts/concat_csv.py"


rule table_fig2_f3:
    """Fig 2D: mean F3 estimates with bootstrap intervals over replicates, at every time scaling."""
    input:
        div=[est_file(*rep, "complete/complete_divergence.csv") for rep in REPS_SCALINGS],
        meta=[est_file(*rep, "complete/meta.csv") for rep in REPS_SCALINGS],
        at2_ind=[est_file(*rep, "at2_ind.csv") for rep in REPS_SCALINGS],
        at2_pop=[est_file(*rep, "at2_pop.csv") for rep in REPS_SCALINGS],
        f3y=[est_file(*rep, "f3y.csv") for rep in REPS_SCALINGS],
        truey=[sim_dir(*rep) + "/true_f3y.csv" for rep in REPS_SCALINGS],
        at2y_ind=[est_file(*rep, "at2y_ind.csv") for rep in REPS_SCALINGS],
        at2y_pop=[est_file(*rep, "at2y_pop.csv") for rep in REPS_SCALINGS],
    output:
        raw=TABLES + "/divergence_raw.csv",
        ci=TABLES + "/fig2_panelD_rmse_ci.csv",
    params:
        mul=TRUTH_PER_SNP,
        sps=[int(rep[0]) for rep in REPS_SCALINGS],
        runs=[rep[2] for rep in REPS_SCALINGS],
        seed=seed("fig2_bootstrap"),
        nboot=config["figures"]["bootstrap_resamples_fig2"],
    conda: "../envs/environment.yml"
    script: "../scripts/merge_divergence.py"
