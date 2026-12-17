# Stage estimate: classical PCA, PPCA (divisor M-q-1), hcPCA (individual and population level, pairwise complete), observed-site-corrected PPCA,
# ADMIXTOOLS 2 2.0.10.
MUL = SIMC["mutation_rate"] * float(SIMC["length"])   # truth per SNP = (truth per bp) x mutation rate x length / n_snps
QLIST = ",".join(str(x) for x in config["q_list"])
MQLIST = ",".join(str(x) for x in config["q_list_missing"])

rule est_complete:
    """complete data: F2(X1,X4) against the number of PCs, divergence-panel statistics, truth per site"""
    input: INP("{sp}", "{mu}", "{run}"), truth = W + "/sim/sp{sp}/mu{mu}/run{run}/true_fstats.csv", f2 = W + "/sim/sp{sp}/mu{mu}/run{run}/true_f2mat"
    output: expand(W + "/est/sp{{sp}}/mu{{mu}}/run{{run}}/complete/{f}.csv", f=["complete_f2curve", "complete_divergence", "meta"])
    params: pre = W + "/sim/sp{sp}/mu{mu}/run{run}/eigen", td = W + "/sim/sp{sp}/mu{mu}/run{run}", out = W + "/est/sp{sp}/mu{mu}/run{run}/complete", q = Q, ql = QLIST, mul = MUL
    resources: mem_mb = 4000, runtime = 20
    conda: "../envs/environment.yml"
    shell: "python {SC}/est_complete.py {params.pre} {params.td} {params.out} {params.q} {params.ql} --mul {params.mul}"

rule est_panel_data:
    """Fig 2B-C and Supplementary Fig. S1: PCs of one replicate (mu = 0.05, run 1, main time scaling)"""
    input: INP(SP0, MU5, 1), truth = sim(SP0, MU5, 1) + "/true_fstats.csv", f2 = sim(SP0, MU5, 1) + "/true_f2mat"
    output: W + "/panels/fig2/fig2_pcs_all_methods.csv", W + "/panels/fig2/fig2_pct_all_methods.csv", W + "/panels/fig2/fig2_fstats.csv"
    params: pre = sim(SP0, MU5, 1) + "/eigen", td = sim(SP0, MU5, 1), out = W + "/panels/fig2", q = Q, ql = QLIST, mul = MUL
    resources: mem_mb = 4000, runtime = 20
    conda: "../envs/environment.yml"
    shell: "python {SC}/est_complete.py {params.pre} {params.td} {params.out} {params.q} {params.ql} --mul {params.mul} --fig2"

rule fig1_inputs:
    """Fig 1: covariance matrices and eigenvalue spectra of one random-graph replicate (config fig1)"""
    input: multiext(gdir(F1["depth"], F1["k"], F1["gid"], F1["rid"]) + "/eigen", ".geno", ".ind", ".snp")
    output: W + "/panels/fig1/fig1_cov_5pop.csv", W + "/panels/fig1/fig1_eigenvalues_common_scale.csv"
    params: pre = gdir(F1["depth"], F1["k"], F1["gid"], F1["rid"]) + "/eigen", out = W + "/panels/fig1", q = F1["q"]
    conda: "../envs/environment.yml"
    shell: "python {SC}/fig1_inputs.py {params.pre} {params.out} {params.q}"

rule est_f3y:
    """F3(X8; X2, X3) at q = Q (Fig 2D, second statistic), classical PCA / PPCA / hcPCA, both designs"""
    input: INP("{sp}", "{mu}", "{run}")
    output: W + "/est/sp{sp}/mu{mu}/run{run}/f3y.csv"
    params: pre = W + "/sim/sp{sp}/mu{mu}/run{run}/eigen", q = Q
    resources: mem_mb = 4000, runtime = 20
    conda: "../envs/environment.yml"
    shell: "python {SC}/est_f3y.py {params.pre} {output} {params.q}"

rule est_missing_f2:
    """Fig 3: F2(X1,X4) against the number of PCs with missing data (scenario A or B), refitting corrected EM PPCA at each rank"""
    input: lambda w: MASK(w.sp, MU5, w.run, w.scen), SC + "/est_missing_f2.py", SC + "/pcalib.py"
    output: W + "/est/sp{sp}/mu" + MU5 + "/run{run}/missing_f2_{scen}.csv"
    params: pre = lambda w: MPRE(w.sp, MU5, w.run, w.scen), ql = MQLIST, it = EM["max_iters"], tol = EM["tol"]
    resources: mem_mb = 4000, runtime = 30
    conda: "../envs/environment.yml"
    shell: "python {SC}/est_missing_f2.py {params.pre} {output} {wildcards.run} {wildcards.scen} {params.ql} {params.it} {params.tol}"

rule est_missing_f4:
    """Supplementary Fig. S2: individual F4 with missing data (scenarios A and B); pairwise hcPCA, observed-site-corrected PPCA,
    observed-site-corrected EM PPCA; block jackknife from per-block sums"""
    input: INP(SP0, "{mu}", "{run}"), lambda w: MASK(SP0, w.mu, w.run, w.scen), SC + "/est_missing_f4.py", SC + "/pcalib.py"
    output: W + "/est/sp" + str(SP0) + "/mu{mu}/run{run}/missing_f4_{scen}.csv"
    params: c = lambda w: sim(SP0, w.mu, w.run) + "/eigen", m = lambda w: MPRE(SP0, w.mu, w.run, w.scen), it = EM["max_iters"], tol = EM["tol"]
    threads: 2
    resources: mem_mb = 6000, runtime = 60
    conda: "../envs/environment.yml"
    shell: "python {SC}/est_missing_f4.py {params.c} {params.m} {wildcards.mu} {wildcards.run} {output} {params.it} {params.tol}"

rule hcpca_quartet:
    """hcPCA (all PCs) on the SNPs observed in all four target individuals (= ADMIXTOOLS 2 allsnps=TRUE), scenario B"""
    input: MASK(SP0, "{mu}", "{run}", "B")
    output: W + "/est/sp" + str(SP0) + "/mu{mu}/run{run}/hcpca_quartet_B.csv"
    params: m = lambda w: sim(SP0, w.mu, w.run) + "/missingB/eigen_pop"
    conda: "../envs/environment.yml"
    shell: "python {SC}/hcpca_quartet.py {params.m} {output} {wildcards.mu} {wildcards.run}"

rule at2_missing:
    """ADMIXTOOLS 2, scenarios A and B: maxmiss=1 (library defaults) and allsnps=TRUE (adjust_pseudohaploid=FALSE, poly_only=FALSE)"""
    input: lambda w: MASK(SP0, w.mu, w.run, w.scen)
    output: W + "/est/sp" + str(SP0) + "/mu{mu}/run{run}/at2_missing_{scen}.csv"
    params: m = lambda w: MPRE(SP0, w.mu, w.run, w.scen)
    resources: at2 = 1, mem_mb = 10000, runtime = 30
    conda: "../envs/environment.yml"
    shell: "Rscript {SC}/at2_missing.R {params.m} {wildcards.mu} {wildcards.run} {output}"

rule at2_f2_missing:
    """ADMIXTOOLS 2 F2(X1,X4) with missing data (scenario A or B), extract_f2 maxmiss=1 (Fig 3 reference)"""
    input: lambda w: MASK(w.sp, MU5, w.run, w.scen)
    output: W + "/est/sp{sp}/mu" + MU5 + "/run{run}/at2_f2_missing_{scen}.csv"
    params: m = lambda w: MPRE(w.sp, MU5, w.run, w.scen)
    resources: at2 = 1, mem_mb = 10000, runtime = 30
    conda: "../envs/environment.yml"
    shell: "Rscript {SC}/at2_f2_missing.R {params.m} {output}"

rule at2_complete:
    """ADMIXTOOLS 2, complete data, population or individual design (adjust_pseudohaploid=FALSE, poly_only=FALSE, maxmiss=1)"""
    input: INP("{sp}", "{mu}", "{run}")
    output: W + "/est/sp{sp}/mu{mu}/run{run}/at2_{mode}.csv"
    params: pre = lambda w: sim(w.sp, w.mu, w.run) + "/eigen"
    resources: at2 = 1, mem_mb = lambda w: 10000 if w.mode == "ind" else 4000, runtime = 30
    conda: "../envs/environment.yml"
    shell: "Rscript {SC}/at2_complete.R {params.pre} {wildcards.mode} {output}"

rule at2_f3y:
    """ADMIXTOOLS 2 F3(X8; X2, X3), complete data (Fig 2D)"""
    input: INP("{sp}", "{mu}", "{run}")
    output: W + "/est/sp{sp}/mu{mu}/run{run}/at2y_{mode}.csv"
    params: pre = lambda w: sim(w.sp, w.mu, w.run) + "/eigen"
    resources: at2 = 1, mem_mb = lambda w: 10000 if w.mode == "ind" else 4000, runtime = 30
    conda: "../envs/environment.yml"
    shell: "Rscript {SC}/at2_f3y.R {params.pre} {wildcards.mode} {output}"

rule equality_check:
    """hcPCA with all PCs equals ADMIXTOOLS 2 (complete data; population and individual design)"""
    input: INP("{sp}", "{mu}", "{run}"), at2 = W + "/est/sp{sp}/mu{mu}/run{run}/at2_pop.csv", ind = W + "/est/sp{sp}/mu{mu}/run{run}/at2_ind.csv"
    output: W + "/est/sp{sp}/mu{mu}/run{run}/equality.csv"
    params: pre = lambda w: sim(w.sp, w.mu, w.run) + "/eigen"
    conda: "../envs/environment.yml"
    shell: "python {SC}/check_equality.py {params.pre} {input.at2} {output} {wildcards.run} {input.ind}"
