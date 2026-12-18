"""Stage simulate: random 5-population admixture scenarios (final version; usage: graph_gen.py OUT.json [SEED_OFFSET [NGRAPH [KS]]]).
Seeds are explicit constants in this file (SEED_OFFSET + 10000(k+1) + 100 gid + attempt); offset 0 = published graphs."""
"""Random 5-population demographic scenarios with contemporaneous pulses.
Tree: coalescent-shaped random topology, root age = 1 (rescaled by depth at simulation time).
Pulse: at time t, source branch s contributes proportion w to target branch tau; both branches must be alive at t
(max(age_s, age_tau) <= t) and must have drifted for at least DELTA since their own split from the parent node:
t <= min(age[parent(s)], age[parent(tau)]) - DELTA   (DELTA = 0.2 of the root depth).
Same graph at every depth (times are fractions of the root age).
"""
import json, itertools, numpy as np
DELTA, WMIN, WMAX = 0.2, 0.15, 0.5
LEAVES = [f"pop{i}" for i in range(1, 6)]

def random_tree(rng):
    """Random topology (random pair merged at each step); internal ages spread evenly: root = 1, the other three
    drawn sorted U(0.15, 0.85) with spacing >= 0.1 (rejection)."""
    while True:
        a = np.sort(rng.uniform(0.15, 0.85, 3))
        if np.all(np.diff(np.r_[a, 1.0]) >= 0.1) and np.all(np.diff(a) >= 0.1): break
    ages = list(a) + [1.0]
    lin = list(LEAVES); rng.shuffle(lin); age = {l: 0.0 for l in lin}; par = {}; kids = {}
    for nid, t in enumerate(ages, 1):
        i, j = rng.choice(len(lin), 2, replace=False); name = f"n{nid}"; x, y = lin[i], lin[j]
        age[name] = float(t); par[x] = par[y] = name; kids[name] = [x, y]
        lin = [v for k, v in enumerate(lin) if k not in (i, j)] + [name]
    return age, par, kids, lin[0]

MIN_SEP, MIN_T = 0.1, 0.05
def add_pulses(rng, age, par, k):
    """Rules: target is a sampled-population lineage (leaf branch), source any other branch; drift allowance DELTA;
    pulse time >= MIN_T; different unordered lineage pairs (no reciprocal); pulse times >= MIN_SEP apart."""
    pulses = []
    for _ in range(k):
        cands = []
        for s_ in [n for n in age if n in par]:
            for t_ in LEAVES:
                if s_ == t_: continue
                if any({s_, t_} == {p["source"], p["target"]} for p in pulses): continue
                lo = max(age[s_], age[t_], MIN_T); hi = min(age[par[s_]], age[par[t_]]) - DELTA
                if hi > lo + 1e-3: cands.append((s_, t_, lo, hi))
        rng.shuffle(cands); done = False
        for s_, t_, lo, hi in cands:
            for _try in range(20):
                t = float(rng.uniform(lo, hi))
                if all(abs(t - p["time"]) >= MIN_SEP for p in pulses):
                    pulses.append(dict(source=s_, target=t_, time=t, weight=float(rng.uniform(WMIN, WMAX)))); done = True; break
            if done: break
        if not done: return None
    return sorted(pulses, key=lambda p: p["time"])

NE_ROOT, NE_SD, NE_MIN, NE_MAX = 1000, 0.35, 250, 4000
def draw_Ne(age, par, root, k, gid):
    """Per-branch population sizes: Brownian random walk of log Ne down the tree (child = parent * exp(N(0, NE_SD))),
    clamped to [NE_MIN, NE_MAX]. Separate RNG stream, fixed per scenario -> constant across replicates and depths;
    trees and pulses are unaffected."""
    rng = np.random.default_rng(SEED_OFFSET + 777000 + 100 * (k + 1) + gid); Ne = {root: float(NE_ROOT)}
    for n in sorted(age, key=lambda n: -age[n]):
        if n == root: continue
        Ne[n] = float(np.clip(Ne[par[n]] * np.exp(rng.normal(0, NE_SD)), NE_MIN, NE_MAX))
    return Ne

SEED_OFFSET = 0   # 0 reproduces the published graphs2.json; set via --seed-offset
def make(k, gid):
    for attempt in range(5000):
        rng = np.random.default_rng(SEED_OFFSET + 10000 * (k + 1) + 100 * gid + attempt)
        age, par, kids, root = random_tree(rng)
        pulses = add_pulses(rng, age, par, k)
        if pulses is not None:
            return dict(k=k, gid=gid, root=root, Ne=draw_Ne(age, par, root, k, gid), age=age, parent=par, children=kids, pulses=pulses, attempt=attempt)
    raise RuntimeError(f"no feasible graph for k={k}, gid={gid}")

if __name__ == "__main__":
    import sys
    out = sys.argv[1]; SEED_OFFSET = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    ngraph = int(sys.argv[3]) if len(sys.argv) > 3 else 10; ks = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [0, 1, 2]
    G = [make(k, g) for k in ks for g in range(1, ngraph + 1)]
    json.dump(G, open(out, "w"), indent=1)
    print(len(G), "graphs; attempts needed:", [g["attempt"] for g in G if g["attempt"]][:10])
