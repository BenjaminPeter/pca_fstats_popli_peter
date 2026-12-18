"""Realized missingness of each F4 target and overlap in the masked quartet."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys

def coverage(prefix):
    names = [line.split()[2] for line in Path(prefix + ".ind").read_text().splitlines()]
    targets = ["pop1_1", "pop2_1", "pop3_1", "pop4_1"]
    idx = [names.index(k) for k in targets]
    g = np.memmap(prefix + ".geno", mode="r", dtype=np.uint8).reshape(-1, len(names)+1)
    assert np.all(g[:, -1] == 10)
    obs = g[:, idx] != ord("9")
    miss = 1.0 - obs.mean(axis=0)
    shared = obs.all(axis=1)
    return dict(**{"miss_" + k: v for k,v in zip(targets, miss)},
                missing_max=miss.max(), missing_mean=miss.mean(),
                sites=len(obs), sites_all4=int(shared.sum()), fraction_all4=shared.mean())

if __name__ == "__main__":
    prefix, mu, run, dest = sys.argv[1:]
    Path(dest).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([dict(mu=float(mu), run=int(run), **coverage(prefix))]).to_csv(dest, index=False)
