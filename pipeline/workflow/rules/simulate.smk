# Stage simulate: ten-population model (slendr/msprime), seeded masks (scenarios A and B), random admixture graphs (msprime).
rule sim_tenpop:
    """slendr ten-population model; seed = seed('sim', sp, mu, run); sp = time scaling x 1000, mu = X3 -> X2 migration proportion"""
    output:
        genfile = W + "/sim/sp{sp}/mu{mu}/run{run}/eigen.geno",
        indfile = W + "/sim/sp{sp}/mu{mu}/run{run}/eigen.ind",
        snpfile = W + "/sim/sp{sp}/mu{mu}/run{run}/eigen.snp",
        outf2 = W + "/sim/sp{sp}/mu{mu}/run{run}/true_f2mat",
        outfile = W + "/sim/sp{sp}/mu{mu}/run{run}/true_fstats.csv"
    params:
        Ne = SIMC["Ne"], nind = SIMC["nind"], length = SIMC["length"], gentime = 30,
        st_array = [1, 2, 5, 5.5], mgen_array = [1.5, 0.4, 0.1, 2.4, 0.2], madm_array = [0.8, 0.5, 0.4, 0.6, 0.6], mgen = 0.5,
        mutation_rate = SIMC["mutation_rate"], recombination_rate = SIMC["recombination_rate"],
        seed = lambda w: seed("sim", w.sp, w.mu, w.run)
    log: W + "/logs/sim_sp{sp}_mu{mu}_run{run}.log"
    resources: mem_mb = 4000, runtime = 30
    conda: "../envs/environment.yml"
    script: "../scripts/simulate_slendr.R"

rule true_f3y:
    """truth for F3(X8; X2, X3) (Fig 2D, second statistic); same model as sim_tenpop, truth only"""
    output: outfile = W + "/sim/sp{sp}/mu{mu}/run{run}/true_f3y.csv"
    params:
        Ne = SIMC["Ne"], nind = SIMC["nind"], length = SIMC["length"], gentime = 30,
        st_array = [1, 2, 5, 5.5], mgen_array = [1.5, 0.4, 0.1, 2.4, 0.2], madm_array = [0.8, 0.5, 0.4, 0.6, 0.6], mgen = 0.5,
        mutation_rate = SIMC["mutation_rate"], recombination_rate = SIMC["recombination_rate"],
        seed = lambda w: seed("sim", w.sp, w.mu, w.run)
    log: W + "/logs/truef3y_sp{sp}_mu{mu}_run{run}.log"
    resources: mem_mb = 4000, runtime = 30
    conda: "../envs/environment.yml"
    script: "../scripts/true_f3y.R"

rule mask_A:
    """scenario A: 50% of genotypes missing in every individual (seeded)"""
    input: INP("{sp}", "{mu}", "{run}")
    output: multiext(W + "/sim/sp{sp}/mu{mu}/run{run}/missing0.5/eigen_pop", ".geno", ".ind", ".snp", "_rates.csv")
    params: inp = W + "/sim/sp{sp}/mu{mu}/run{run}/eigen", out = W + "/sim/sp{sp}/mu{mu}/run{run}/missing0.5/eigen_pop",
            seed = lambda w: seed("maskA", w.sp, w.mu, w.run), rate = config["miss_rate"]
    resources: mem_mb = 2000, runtime = 10
    conda: "../envs/environment.yml"
    shell: "python {SC}/mask_genotypes.py {params.inp} {params.out} A {params.seed} {params.rate}"

rule mask_B:
    """scenario B: per-individual missing rate ~ U(0, 0.9) (seeded)"""
    input: INP("{sp}", "{mu}", "{run}")
    output: multiext(W + "/sim/sp{sp}/mu{mu}/run{run}/missingB/eigen_pop", ".geno", ".ind", ".snp", "_rates.csv")
    params: inp = W + "/sim/sp{sp}/mu{mu}/run{run}/eigen", out = W + "/sim/sp{sp}/mu{mu}/run{run}/missingB/eigen_pop",
            seed = lambda w: seed("maskB", w.sp, w.mu, w.run)
    resources: mem_mb = 2000, runtime = 10
    conda: "../envs/environment.yml"
    shell: "python {SC}/mask_genotypes.py {params.inp} {params.out} B {params.seed}"

rule graph_gen:
    """random five-population graphs (explicit seeds inside graph_gen.py; seed_offset 0 reproduces the published graphs2.json)"""
    output: W + "/graphs/graphs.json"
    params: off = GC["seed_offset"], ng = GC["n_graphs"], ks = ",".join(str(k) for k in GC["ks"])
    conda: "../envs/environment.yml"
    shell: "python {SC}/graph_gen.py {output} {params.off} {params.ng} {params.ks}"

rule graph_sim:
    input: W + "/graphs/graphs.json"
    output:
        multiext(W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/eigen", ".geno", ".ind", ".snp"),
        truth = W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/truth_f2.csv",
        meta = W + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/meta.json"
    params: out = lambda w: gdir(w.depth, w.k, w.gid, w.rid), seed = lambda w: seed("graph", w.depth, w.k, w.gid, w.rid),
            nind = GC["nind"], length = GC["length"]
    resources: mem_mb = 3000, runtime = 20
    conda: "../envs/environment.yml"
    shell: "python {SC}/graph_sim.py --edges {input} --k {wildcards.k} --gid {wildcards.gid} --depth {wildcards.depth} --rid {wildcards.rid} --out {params.out} --seed {params.seed} --nind {params.nind} --length {params.length}"
