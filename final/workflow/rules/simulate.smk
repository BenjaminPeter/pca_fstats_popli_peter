# Simulations: the ten-population model (slendr), masks for the two missing-data scenarios, random admixture graphs (msprime).

TENPOP_PARAMS = dict(
    Ne=TENPOP["Ne"], nind=TENPOP["nind"], length=TENPOP["length"], gentime=TENPOP["generation_time"],
    st_array=TENPOP["split_times"], mgen_array=TENPOP["admixture_times"], madm_array=TENPOP["admixture_proportions"],
    mgen=TENPOP["migration_time"], mutation_rate=TENPOP["mutation_rate"], recombination_rate=TENPOP["recombination_rate"])


rule simulate_tenpop:
    """Ten-population model at time scaling {sp}/1000 with an X3 -> X2 pulse of proportion {mu}; true F-statistics."""
    output:
        genfile=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen.geno",
        indfile=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen.ind",
        snpfile=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen.snp",
        outf2=WORK + "/sim/sp{sp}/mu{mu}/run{run}/true_f2mat",
        outfile=WORK + "/sim/sp{sp}/mu{mu}/run{run}/true_fstats.csv",
    params:
        **TENPOP_PARAMS,
        seed=lambda w: seed("sim", w.sp, w.mu, w.run),
    log: LOGS + "/sim_sp{sp}_mu{mu}_run{run}.log"
    resources: mem_mb=4000, runtime=30
    conda: "../envs/environment.yml"
    script: "../scripts/simulate_slendr.R"


rule true_f3_x8:
    """True F3(X8; X2, X3) for Fig 2D (same model and seed as simulate_tenpop; truth only)."""
    output:
        outfile=WORK + "/sim/sp{sp}/mu{mu}/run{run}/true_f3y.csv",
    params:
        **TENPOP_PARAMS,
        seed=lambda w: seed("sim", w.sp, w.mu, w.run),
    log: LOGS + "/truef3y_sp{sp}_mu{mu}_run{run}.log"
    resources: mem_mb=4000, runtime=30
    conda: "../envs/environment.yml"
    script: "../scripts/true_f3y.R"


rule mask_scenario_A:
    """Missing-data scenario A: the same fraction of genotypes missing in every individual."""
    input: eigenstrat(WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen")
    output: multiext(WORK + "/sim/sp{sp}/mu{mu}/run{run}/missing0.5/eigen_pop", ".geno", ".ind", ".snp", "_rates.csv")
    params:
        complete=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen",
        masked=WORK + "/sim/sp{sp}/mu{mu}/run{run}/missing0.5/eigen_pop",
        seed=lambda w: seed("maskA", w.sp, w.mu, w.run),
        rate=config["missing"]["rate_A"],
    resources: mem_mb=2000, runtime=10
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/mask_genotypes.py {params.complete} {params.masked} A {params.seed} {params.rate}"


rule mask_scenario_B:
    """Missing-data scenario B: per-individual missing rate drawn from U(0, 0.9)."""
    input: eigenstrat(WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen")
    output: multiext(WORK + "/sim/sp{sp}/mu{mu}/run{run}/missingB/eigen_pop", ".geno", ".ind", ".snp", "_rates.csv")
    params:
        complete=WORK + "/sim/sp{sp}/mu{mu}/run{run}/eigen",
        masked=WORK + "/sim/sp{sp}/mu{mu}/run{run}/missingB/eigen_pop",
        seed=lambda w: seed("maskB", w.sp, w.mu, w.run),
    resources: mem_mb=2000, runtime=10
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/mask_genotypes.py {params.complete} {params.masked} B {params.seed}"


rule random_graphs:
    """Random five-population admixture graphs (seeds inside graph_gen.py)."""
    output: WORK + "/graphs/graphs.json"
    params:
        seed_offset=GRAPHS["seed_offset"],
        n_graphs=GRAPHS["n_graphs"],
        pulses=",".join(str(k) for k in GRAPHS["pulses"]),
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/graph_gen.py {output} {params.seed_offset} {params.n_graphs} {params.pulses}"


rule simulate_graph:
    """One msprime simulation of random graph {gid} with {k} pulses and root depth {depth}; true F2."""
    input: graphs=WORK + "/graphs/graphs.json"
    output:
        eigenstrat(WORK + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/eigen"),
        truth=WORK + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/truth_f2.csv",
        meta=WORK + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/meta.json",
    params:
        out=lambda w: graph_dir(w.depth, w.k, w.gid, w.rid),
        seed=lambda w: seed("graph", w.depth, w.k, w.gid, w.rid),
        nind=GRAPHS["nind"],
        length=GRAPHS["length"],
    resources: mem_mb=3000, runtime=20
    conda: "../envs/environment.yml"
    shell:
        "python {SCRIPTS}/graph_sim.py --edges {input.graphs} --k {wildcards.k} --gid {wildcards.gid}"
        " --depth {wildcards.depth} --rid {wildcards.rid} --out {params.out} --seed {params.seed}"
        " --nind {params.nind} --length {params.length}"
