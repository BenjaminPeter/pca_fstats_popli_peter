"""Join each scenario's estimates to the complete-data reference for that replicate."""
from pathlib import Path
import pandas as pd

sn = snakemake
keys = ["mu", "run"]
rows = []
for sc, out in zip("AB", sn.output.allf4):
    def collect(files):
        return pd.concat([pd.read_csv(f) for f in files if Path(f).stem.endswith("_" + sc)],
                         ignore_index=True)
    f4, at2 = collect(sn.input.f4), collect(sn.input.at2)
    f4.to_csv(out, index=False)
    complete = f4.method == "a_complete_hcPCA_all"
    ref = f4.loc[complete, keys + ["f4_full"]].rename(columns={"f4_full": "ref"})
    keep = ["b_pairwise_hcPCA_9", "b_pairwise_hcPCA_all", "e_obscorr_PPCA_9",
            "f_EM_PPCA9_PPCA_9", "g_EM_hcPCA9_hcPCA_9"]
    estimates = f4.loc[f4.method.isin(keep), keys + ["method", "f4_jk", "se", "z"]]
    names = {"allsnps_4ind": "at2_allsnps", "maxmiss1_104ind": "at2_maxmiss1"}
    a = at2.loc[at2.setting.isin(names) & (at2.statistic == "f4(X1,X2;X3,X4)")].copy()
    a["method"] = a.setting.map(names)
    a = a.rename(columns={"est": "f4_jk"})
    combined = pd.concat([estimates, a[estimates.columns]], ignore_index=True)
    x = combined.merge(ref, on=keys, validate="many_to_one")
    if len(x) != 7 * len(ref) or x.duplicated(keys + ["method"]).any():
        raise ValueError(f"Incomplete or duplicate Fig. S2 inputs for scenario {sc}")
    if sc == "B":
        rates = pd.concat([pd.read_csv(path) for path in sn.input.rates])
        x = x.merge(rates, on=keys, how="left", validate="many_to_one")
        if x.sites_all4.isna().any():
            raise ValueError("Missing quartet coverage")
    rows.append(x.assign(scenario=sc))
pd.concat(rows, ignore_index=True).to_csv(sn.output.inp, index=False)
