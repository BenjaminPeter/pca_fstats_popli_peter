# Every number quoted in the manuscript and supplement (results/numbers.csv, one row per value with its source file),
# and every seed used by the workflow (results/seeds.csv).

def human_origins(path):
    return path if AADR_ON else []


rule numbers:
    """All quoted values: results/numbers.csv (id, value, source)."""
    input:
        div=rules.table_fig2_f3.output.ci,
        fig2=rules.example_replicate_pcs.output.fstats,
        fig3=rules.table_fig3.output.data,
        fig3_ref=rules.table_fig3.output.ref,
        equality=rules.table_equality.output[0],
        f4rates=TABLES + "/figS2_f4_tests_panelBC_rates.csv",
        f4sum=TABLES + "/figS2_f4_tests_summary_by_method.csv",
        allf4=rules.table_figS2.output.allf4,
        gB=TABLES + "/fig4_data_B_pooled.csv",
        gq=TABLES + "/graphs_qedge.csv",
        f2_modern=human_origins(FIGDATA + "/modern_f2_v66.csv"),
        f2_world=human_origins(FIGDATA + "/world_f2_v66.csv"),
        f2_anc=human_origins(FIGDATA + "/anc_f2_v66.csv"),
        fst=human_origins(FIGDATA + "/v66_fst_variance_summary.csv"),
        units=human_origins(FIGDATA + "/v66_fst_pc_units.csv"),
        f3mds=human_origins(TABLES + "/aadr_ancx_f3_mds.csv"),
    output: RESULTS + "/numbers.csv"
    params:
        profile=config["profile"],
        q=Q,
        fig2dir=WORK + "/panels/fig2",
        aadr=AADR_ON,
    conda: "../envs/environment.yml"
    script: "../scripts/make_numbers.py"


rule seeds:
    """Every seed used by the workflow: results/seeds.csv (stage, keys, seed)."""
    output: RESULTS + "/seeds.csv"
    run:
        rows = [("global_seed", "", config["global_seed"])]
        sims = sorted(set(REPS_F4_TESTS + REPS_SCALINGS))
        masked = sorted(set(REPS_F4_TESTS + REPS_FIG3))
        rows += [("sim", f"sp{sp},mu{mu},run{r}", seed("sim", sp, mu, r)) for sp, mu, r in sims]
        rows += [("maskA", f"sp{sp},mu{mu},run{r}", seed("maskA", sp, mu, r)) for sp, mu, r in masked]
        rows += [("maskB", f"sp{sp},mu{mu},run{r}", seed("maskB", sp, mu, r)) for sp, mu, r in masked]
        rows += [("graph", f"depth{d},k{k},g{g},run{r}", seed("graph", d, k, g, r)) for d, k, g, r in REPS_GRAPHS]
        rows += [("fig2_bootstrap", "", seed("fig2_bootstrap"))]
        with open(output[0], "w") as fh:
            fh.write("stage,keys,seed\n")
            fh.writelines(f'{a},"{b}",{c}\n' for a, b, c in rows)
