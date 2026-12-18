# Random admixture graphs (Figs 1, 4 and Supplementary Fig. S3): ADMIXTOOLS 2 and PCA-based F-statistics per replicate.

def graph_eigenstrat(w):
    return eigenstrat(graph_dir(w.depth, w.k, w.gid, w.rid) + "/eigen")


rule admixtools2_graph:
    """ADMIXTOOLS 2 F2 of one random-graph replicate (extract_f2, complete data)."""
    input: graph_eigenstrat
    output: WORK + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/adm/f2mat_A.csv"
    params:
        prefix=lambda w: graph_dir(w.depth, w.k, w.gid, w.rid) + "/eigen",
        out=lambda w: graph_dir(w.depth, w.k, w.gid, w.rid) + "/adm",
    resources: at2=1, mem_mb=4000, runtime=20
    conda: "../envs/environment.yml"
    shell: "Rscript {SCRIPTS}/at2_graph.R {params.prefix} {params.out}"


rule estimate_graph:
    """Errors of F2, F3 and F4 at q PCs and F2 error against the number of PCs, one random-graph replicate."""
    input:
        graph_eigenstrat,
        truth=WORK + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/truth_f2.csv",
        at2=WORK + "/graphs/depth{depth}/k{k}/g{gid}/run{rid}/adm/f2mat_A.csv",
    output: expand(WORK + "/graphs/depth{{depth}}/k{{k}}/g{{gid}}/run{{rid}}/res_{f}.csv", f=["metrics", "qsweep"])
    params:
        dir=lambda w: graph_dir(w.depth, w.k, w.gid, w.rid),
        out=lambda w: graph_dir(w.depth, w.k, w.gid, w.rid) + "/res",
        q=GRAPHS["q"],
    resources: mem_mb=2000, runtime=10
    conda: "../envs/environment.yml"
    shell:
        "python {SCRIPTS}/graph_estimate.py {params.dir} {params.out} {wildcards.depth} {wildcards.k}"
        " {wildcards.gid} {wildcards.rid} {params.q}"


rule fig1_matrices:
    """Fig 1: covariance matrices and eigenvalue spectra of the example random-graph replicate."""
    input: eigenstrat(graph_dir(*FIG1_REP) + "/eigen")
    output:
        cov=WORK + "/panels/fig1/fig1_cov_5pop.csv",
        eig=WORK + "/panels/fig1/fig1_eigenvalues_common_scale.csv",
    params:
        prefix=graph_dir(*FIG1_REP) + "/eigen",
        out=WORK + "/panels/fig1",
    conda: "../envs/environment.yml"
    shell: "python {SCRIPTS}/fig1_inputs.py {params.prefix} {params.out} {FIG1[q]}"


FIG4_TABLES = [TABLES + f"/fig4_data_{f}.csv" for f in ["A_segments", "A_leaves", "A_pulses", "B_pooled", "C_error_vs_q"]]
FIGS3_TABLES = [TABLES + f"/graphs_by_pulse_{f}.csv" for f in ["B", "C", "qedge"]]

rule table_graphs:
    """Figs 4 and S3: example topologies, errors pooled over replicates, error against the number of PCs."""
    input:
        graphs=WORK + "/graphs/graphs.json",
        metrics=[graph_dir(*rep) + "/res_metrics.csv" for rep in REPS_GRAPHS],
        qsweep=[graph_dir(*rep) + "/res_qsweep.csv" for rep in REPS_GRAPHS],
    output:
        FIG4_TABLES,
        TABLES + "/graphs_metrics_per_replicate.csv",
        TABLES + "/graphs_qedge.csv",
        FIGS3_TABLES,
    params: out=TABLES + "/"
    conda: "../envs/environment.yml"
    script: "../scripts/merge_graphs.py"
