# Shared definitions: folders, the seed scheme, replicate sets and file-name helpers.
# No absolute path appears in any rule file: every location comes from config["paths"] or from this repository.
import hashlib, os

# ------------------------------------------------------------------ folders
# Config paths may be relative to the folder snakemake runs in; they are made absolute because some rules change directory.
WORK = os.path.abspath(config["paths"]["work"])
RESULTS = os.path.abspath(config["paths"]["results"])
AADR_DIR = os.path.abspath(config["paths"]["aadr"])
FIGURES = RESULTS + "/figures"
TABLES = RESULTS + "/tables"
SCRIPTS = os.path.join(workflow.basedir, "scripts")
RESOURCES = os.path.abspath(os.path.join(workflow.basedir, "..", "resources"))
LOGS = WORK + "/logs"

# ------------------------------------------------------------------ seeds
def seed(stage, *keys):
    """Seed of a simulation, mask or bootstrap: SHA-256(global_seed|stage|keys) mod 2^31-4 (room for seed+1, seed+2).
    Unchanged from the runs reported in the manuscript."""
    text = str(config["global_seed"]) + "|" + stage + "|" + "|".join(str(k) for k in keys)
    return int(hashlib.sha256(text.encode()).hexdigest()[:12], 16) % (2 ** 31 - 4)

# ------------------------------------------------------------------ ten-population model: replicate sets
TENPOP = config["tenpop"]
MAIN_SCALING = str(TENPOP["main_scaling"])
MIGRATIONS = [str(m) for m in config["migration_proportions"]]
FOCAL_MIG = str(config["focal_migration"])
SCALINGS = [str(s) for s in config["time_scalings"]]
Q = config["q"]
EM = config["em"]
assert FOCAL_MIG in MIGRATIONS and MAIN_SCALING in SCALINGS
assert set(str(s) for s in config["time_scalings_fig3"]) <= set(SCALINGS)
assert config["runs_equality_check"] <= config["runs_per_scaling"]

# A replicate is (time scaling, migration proportion, run).
REPS_F4_TESTS = [(MAIN_SCALING, m, r) for m in MIGRATIONS for r in range(1, config["runs_f4_tests"] + 1)]           # Fig S2
REPS_SCALINGS = [(s, FOCAL_MIG, r) for s in SCALINGS for r in range(1, config["runs_per_scaling"] + 1)]           # Fig 2D
REPS_FIG3 = [rep for rep in REPS_SCALINGS if rep[0] in [str(s) for s in config["time_scalings_fig3"]]]             # Fig 3
REPS_EQUALITY = [(MAIN_SCALING, FOCAL_MIG, r) for r in range(1, config["runs_equality_check"] + 1)]
EXAMPLE_REP = (MAIN_SCALING, FOCAL_MIG, config["example_run"])                                                    # Figs 2B-C, S1

def sim_dir(sp, mu, run):
    """folder of one ten-population simulation (sp = time scaling x 1000, mu = X3 -> X2 migration proportion)"""
    return f"{WORK}/sim/sp{sp}/mu{mu}/run{run}"

def est_file(sp, mu, run, name):
    """per-replicate estimate"""
    return f"{WORK}/est/sp{sp}/mu{mu}/run{run}/{name}"

def eigenstrat(prefix):
    return multiext(prefix, ".geno", ".ind", ".snp")

def masked_prefix(sp, mu, run, scenario):
    """EIGENSTRAT prefix of the masked data: scenario A (50% missing everywhere) or B (per-individual rate)"""
    return sim_dir(sp, mu, run) + ("/missing0.5" if scenario == "A" else "/missingB") + "/eigen_pop"

# ------------------------------------------------------------------ random admixture graphs: replicate sets
GRAPHS = config["graphs"]
# A graph replicate is (root depth, number of pulses, graph id, simulation id).
REPS_GRAPHS = [(d, k, g, r) for d in GRAPHS["depths"] for k in GRAPHS["pulses"]
               for g in range(1, GRAPHS["n_graphs"] + 1) for r in range(1, GRAPHS["n_reps"] + 1)]
FIG1 = config["fig1"]
FIG1_REP = (FIG1["depth"], FIG1["pulses"], FIG1["graph"], FIG1["rep"])
assert FIG1_REP in REPS_GRAPHS, "the Fig 1 replicate must be one of the random-graph replicates"

def graph_dir(depth, k, gid, rid):
    return f"{WORK}/graphs/depth{depth}/k{k}/g{gid}/run{rid}"

# ------------------------------------------------------------------ Human Origins
AADR_ON = bool(config["aadr"]["enabled"])
AADR_WORK = WORK + "/aadr"
AADR_RES = RESOURCES + "/aadr"
PANELS = ["we_v66", "world_v66", "ancx_v66"]                      # West Eurasia, worldwide, ancient (+ West Eurasian reference)
PSEUDOHAPLOID_PANELS = {"ancxph_v66": "ancx_v66", "weph_v66": "we_v66"}   # robustness check -> source panel
FIGDATA = AADR_WORK + "/figdata"
FIGDATA_PH = AADR_WORK + "/figdata_ph"

wildcard_constraints:
    sp="[0-9]+", mu="[0-9.]+", run="[0-9]+", depth="[0-9]+", k="[0-9]+", gid="[0-9]+", rid="[0-9]+",
    scen="A|B", mode="pop|ind", panel="|".join(PANELS + list(PSEUDOHAPLOID_PANELS))
