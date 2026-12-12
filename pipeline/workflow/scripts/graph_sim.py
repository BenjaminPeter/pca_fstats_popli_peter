"""Stage simulate (final graph simulator; random seed passed explicitly via --seed, derived in the Snakefile from global_seed;
eigen.geno_pc removed). Simulate one random admixture graph at a given depth and write EIGENSTRAT + truth.

Graph: edge list (admixtools::random_admixturegraph), 5 leaves pop1..pop5, present-day samples only.
Node ages = longest path from the leaves with per-graph random edge lengths (U(0.3,1)), rescaled so the
root age equals `depth` generations. Admixture weights per graph ~ U(0.2,0.8). Ne is constant.
Truth: per-site F2 between populations = branch-mode f2 from an independent large-sample simulation of the
same demography, divided by the total branch length per bp of the observed sample (the expected number of
SNPs per bp is proportional to it), i.e. the same per-site scale as ADMIXTOOLS2.
"""
import argparse, json, os
import numpy as np, pandas as pd, msprime, tskit

LEAVES = [f"pop{i}" for i in range(1, 6)]

def load_graph(graphs_json, k, gid):
    import json
    for g in json.load(open(graphs_json)):
        if g["k"] == k and g["gid"] == gid: return g
    raise KeyError((k, gid))

def build_demography(g, depth, Ne):
    """Scenario = tree (ages are fractions of the root age) + contemporaneous pulses.
    Each node is a population that exists from its age up to its parent's age (forward: from the parent's
    split); at each internal node the two child populations merge into the node's population. A pulse at time t
    from source s into target tau is a backward mass migration of proportion w from tau to s (forward: s
    contributes w to tau); both populations exist at that time by construction."""
    age = {n: a * depth for n, a in g["age"].items()}
    d = msprime.Demography()
    for n in sorted(age): d.add_population(name=n, initial_size=g.get("Ne", {}).get(n, Ne))
    for n, ks in g["children"].items(): d.add_population_split(time=age[n], derived=ks, ancestral=n)
    for p in g["pulses"]:
        d.add_mass_migration(time=p["time"] * depth, source=p["target"], dest=p["source"], proportion=p["weight"])
    d.sort_events()
    return d, age, {f"{p['source']}->{p['target']}@{p['time']:.3f}": p["weight"] for p in g["pulses"]}

def analytic_f2(dem, mu=1e-8):
    """Peter (2016): F2(A,B) = E[T_AB] - (E[T_AA] + E[T_BB]) / 2 from exact expected two-lineage coalescence times
    (msprime DemographyDebugger, which handles splits and admixture pulses). Returned in units of generations;
    the expected summed-over-sites f2 per bp is 2*mu*F2_T (two lineages -> 2 branches)."""
    dbg = dem.debug()
    T = np.zeros((5, 5))
    for i, a in enumerate(LEAVES):
        for j, b in enumerate(LEAVES):
            T[i, j] = dbg.mean_coalescence_time(lineages={a: 2}) if i == j else dbg.mean_coalescence_time(lineages={a: 1, b: 1})
    d = np.diag(T)
    return T - (d[:, None] + d[None, :]) / 2 * (1 - np.eye(5)) , T

def write_eigenstrat(ts, out, prefix_pops=LEAVES):
    G = ts.genotype_matrix().astype(np.int8)                       # sites x haploid nodes
    inds = list(ts.individuals()); dos = np.stack([G[:, list(i.nodes)].sum(1) for i in inds], 1)
    pop_of = [ts.population(i.population).metadata["name"] for i in inds]
    cnt = {}; names = []
    for p in pop_of: cnt[p] = cnt.get(p, 0) + 1; names.append(f"{p}_{cnt[p]}")
    keep = (dos.sum(1) > 0) & (dos.sum(1) < 2 * dos.shape[1])      # polymorphic in the sample
    dos = dos[keep]; pos = ts.tables.sites.position[keep].astype(np.int64)
    with open(f"{out}/eigen.ind", "w") as f:
        for n, p in zip(names, pop_of): f.write(f"{n}\tU\t{p}\n")
    with open(f"{out}/eigen.snp", "w") as f:
        for i, x in enumerate(pos): f.write(f"snp{i}\t1\t{x/1e8:.8f}\t{x}\tA\tG\n")
    with open(f"{out}/eigen.geno", "w") as f:
        for r in dos: f.write("".join(map(str, r)) + "\n")
    return dos.shape

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edges", required=True); ap.add_argument("--k", type=int, required=True); ap.add_argument("--gid", type=int, required=True)
    ap.add_argument("--depth", type=float, required=True); ap.add_argument("--rid", type=int, required=True); ap.add_argument("--out", required=True); ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--sim_truth", action="store_true"); ap.add_argument("--Ne", type=int, default=1000); ap.add_argument("--nind", type=int, default=10)
    ap.add_argument("--length", type=float, default=1e8); ap.add_argument("--truth_length", type=float, default=3e7); ap.add_argument("--truth_n", type=int, default=50)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    g = load_graph(a.edges, a.k, a.gid)
    dem, age, w = build_demography(g, a.depth, a.Ne)
    seed = a.seed
    ts = msprime.sim_ancestry(samples={p: a.nind for p in LEAVES}, demography=dem, sequence_length=a.length, recombination_rate=1e-8, random_seed=seed, ploidy=2)
    T = ts.segregating_sites(mode="branch", span_normalise=True)
    ts = msprime.sim_mutations(ts, rate=1e-8, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    shape = write_eigenstrat(ts, a.out)
    # analytical truth (Peter 2016): expected pairwise coalescence times; per-site scale = 2*mu*F2_T*L / n_snps
    F2T, Tmat = analytic_f2(dem)
    F = 2 * 1e-8 * a.length * F2T / shape[0]; np.fill_diagonal(F, 0)
    np.savetxt(f"{a.out}/truth_f2.csv", F, delimiter=",")
    np.savetxt(f"{a.out}/expected_coal_times.csv", Tmat, delimiter=",")
    if a.sim_truth:
        tt = msprime.sim_ancestry(samples={p: a.truth_n for p in LEAVES}, demography=dem, sequence_length=a.truth_length, recombination_rate=1e-8, random_seed=seed + 2, ploidy=2)
        names = [q.metadata["name"] for q in tt.populations()]
        ss = [list(tt.samples(population=names.index(p))) for p in LEAVES]
        pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
        f2 = tt.f2(ss, indexes=pairs, mode="branch", span_normalise=True); Fs = np.zeros((5, 5))
        for (i, j), v in zip(pairs, f2): Fs[i, j] = Fs[j, i] = v / T
        np.savetxt(f"{a.out}/truth_f2_simulated.csv", Fs, delimiter=",")
    json.dump(dict(k=a.k, gid=a.gid, depth=a.depth, rid=a.rid, n_snps=int(shape[0]), n_inds=int(shape[1]), T_per_bp=float(T), ages=age, admix_w=w), open(f"{a.out}/meta.json", "w"), indent=1)
    print("ok", shape, "T", T)

if __name__ == "__main__": main()
