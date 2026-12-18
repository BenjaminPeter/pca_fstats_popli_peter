"""Stage simulate: seeded genotype masks for the 10-population model.
Scenario A: a fixed fraction `rate` of all genotype cells set to missing (uniform without replacement; original sim_functions.missing).
Scenario B: per-individual missing rate ~ Uniform(0, 0.9), cells missing independently (original lse_pairwise/scenarios.py make_mask).
Writes <out>.geno/.ind/.snp (EIGENSTRAT, 9 = missing) and <out>_rates.csv (per-individual observed fraction).
usage: mask_genotypes.py IN_PREFIX OUT_PREFIX SCENARIO(A|B) SEED [RATE]"""
import sys, os, shutil, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
inp, out, scen, seed = sys.argv[1:5]; rate = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5
rng = np.random.default_rng(int(seed))
g, lab, pos = P.read_eigenstrat(inp); g = g.copy()
if scen == "A":
    idx = rng.choice(g.size, int(g.size * rate), replace=False); g.ravel()[idx] = 9
elif scen == "B":
    p = rng.uniform(0, 0.9, g.shape[1]); g[rng.random(g.shape) < p[None, :]] = 9
else: raise SystemExit("scenario must be A or B")
os.makedirs(os.path.dirname(out), exist_ok=True)
P.write_eigenstrat_geno(out + ".geno", g)
shutil.copy(inp + ".ind", out + ".ind"); shutil.copy(inp + ".snp", out + ".snp")
pd.DataFrame({"ind": lab, "observed_fraction": (g != 9).mean(0)}).to_csv(out + "_rates.csv", index=False)
