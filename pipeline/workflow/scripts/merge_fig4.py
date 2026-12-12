"""Stage figures: per-replicate inputs of Fig 4 and the missing-data supplementary figure.
Joins hcPCA / observed-site-corrected PPCA / EM rows (est_missing_f4; EM to convergence, at most em.max_iters iterations) with ADMIXTOOLS 2 (maxmiss=1 library defaults;
allsnps=TRUE) from at2_missing.R; ref = complete-data hcPCA, all PCs (= ADMIXTOOLS 2 on complete data).
fig4_input.csv columns: mu, run, method, f4_jk, se, z, ref."""
import pandas as pd, numpy as np
sn = snakemake
f4 = pd.concat([pd.read_csv(f) for f in sn.input.f4]); f4.to_csv(sn.output.allf4, index=False); a = pd.concat([pd.read_csv(f) for f in sn.input.at2]); qd = pd.concat([pd.read_csv(f) for f in sn.input.quartet])
ref = f4[f4.method == "a_complete_hcPCA_all"][["mu", "run", "f4_full"]].rename(columns={"f4_full": "ref"})
keep = ["b_pairwise_hcPCA_9", "b_pairwise_hcPCA_all", "e_obscorr_PPCA_9", "f_EM_PPCA9_PPCA_9"]
x = f4[f4.method.isin(keep)][["mu", "run", "method", "f4_jk", "se", "z"]].merge(ref, on=["mu", "run"])
for setting, name in (("allsnps_4ind", "at2_allsnps"), ("maxmiss1_104ind", "at2_maxmiss1")):
    s = a[(a.setting == setting) & (a.statistic == "f4(X1,X2;X3,X4)")][["mu", "run", "est", "se", "z"]].rename(columns={"est": "f4_jk"})
    s = s.merge(ref, on=["mu", "run"]); s["method"] = name; x = pd.concat([x, s[x.columns]])
x["mu"] = x.mu.astype(float); x.to_csv(sn.output.inp, index=False)
qd["mu"] = qd.mu.astype(float); qd.to_csv(sn.output.quartet, index=False)
