"""Stage test: exact-identity check. Population-level hcPCA with all PCs vs ADMIXTOOLS 2 (adjust_pseudohaploid=FALSE, poly_only=FALSE),
population-based design, complete data, one replicate: max |difference| of the seven Table S1 statistics.
Also individual-based design: individual hcPCA (all PCs) vs ADMIXTOOLS 2 individual design.
usage: check_equality.py PREFIX AT2_POP.csv OUT.csv RUN [AT2_IND.csv]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
pre, at2, out, run = sys.argv[1:5]
g, lab, pos = P.read_eigenstrat(pre); pop = np.array([l.split("_")[0] for l in lab])
names = sorted(set(pop), key=lambda s: int(s[3:])); Mm = np.stack([(pop == n).astype(float) for n in names], 1)
Gp = P.pop_lse_G(g, Mm); idx = [names.index(f"pop{k}") for k in (1, 2, 3, 4)]
d = np.diag(Gp)[idx]; f = d[:, None] + d[None, :] - 2 * Gp[np.ix_(idx, idx)]
mine = dict(zip(P.STATS, P.stats_from_f2(f)))
a = pd.read_csv(at2).set_index("statistic").value
rows = [dict(design="population", run=int(run), statistic=s, hcpca_all_pcs=mine[s], admixtools2=a[s], abs_diff=abs(mine[s] - a[s])) for s in P.STATS]
if len(sys.argv) > 5:
    Cp, Gh, Cc = P.complete_matrices(g); fi = P.f2_from_T(Gh, P.groups_ind(lab)); mi = dict(zip(P.STATS, P.stats_from_f2(fi))); ai = pd.read_csv(sys.argv[5]).set_index("statistic").value
    rows += [dict(design="individual", run=int(run), statistic=s, hcpca_all_pcs=mi[s], admixtools2=ai[s], abs_diff=abs(mi[s] - ai[s])) for s in P.STATS]
os.makedirs(os.path.dirname(out) or ".", exist_ok=True); pd.DataFrame(rows).to_csv(out, index=False); print("ok", out)
