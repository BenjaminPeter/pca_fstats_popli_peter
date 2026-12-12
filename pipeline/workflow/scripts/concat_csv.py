import pandas as pd
sn = snakemake; pd.concat([pd.read_csv(f) for f in sn.input]).to_csv(sn.output[0], index=False)
