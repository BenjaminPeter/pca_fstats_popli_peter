#!/usr/bin/env python3
"""Supplementary Table S1: all groups of the three Human Origins panels (AADR v66.p1).
Present-day groups (West Eurasian and worldwide panels; the West Eurasian groups are also the present-day part of the
ancient panel) are sorted by name, ancient groups by median date. Country is the most common AADR political entity.
Group names may break after underscores (fixed-width column in the supplement).
usage: table_populations.py PANELS_DIR HO.anno OUT.csv OUT.tex   (rows of the longtable body; caption and header stay in the .tex)"""
import sys, os, pandas as pd
pdir, anno, out_csv, out_tex = sys.argv[1:5]
an = pd.read_csv(anno, sep="\t", usecols=[0, 16], low_memory=False); an.columns = ["gid", "country"]
panels = {"we": "we_v66", "world": "world_v66", "anc": "ancx_v66"}
tabs = {k: pd.read_csv(os.path.join(pdir, f"{v}.panel_table.csv")).merge(an, on="gid", how="left") for k, v in panels.items()}
allr = pd.concat(tabs.values()).drop_duplicates("gid")
g = allr.groupby("pop").agg(country=("country", lambda x: x.mode().iat[0] if len(x.dropna()) else ""),
                            median_bp=("bp", "median"), snps_ho=("snps_ho", "median")).reset_index()
for k, t in tabs.items(): g = g.merge(t.groupby("pop").size().rename(f"n_{k}").reset_index(), on="pop", how="left")
g = g.fillna({f"n_{k}": 0 for k in tabs}).astype({f"n_{k}": int for k in tabs})
g["section"] = ["Ancient" if b > 0 else ("Present-day, West Eurasia" if n > 0 else "Present-day, worldwide") for b, n in zip(g.median_bp, g.n_we)]
order = {"Present-day, West Eurasia": 0, "Present-day, worldwide": 1, "Ancient": 2}
g["o"] = g.section.map(order); g["negbp"] = -g.median_bp
g = g.sort_values(["o", "negbp", "pop"]).drop(columns=["o", "negbp"])
g[["section", "pop", "country", "median_bp", "n_we", "n_world", "n_anc", "snps_ho"]].to_csv(out_csv, index=False)
f = lambda x: f"{int(round(x)):,}"; n = lambda x: str(x) if x else "--"; esc = lambda s: str(s).replace("_", "\\_").replace("&", "\\&")
with open(out_tex, "w") as fh:
    for sec, d in g.groupby("section", sort=False):
        fh.write(f"\\midrule\n\\multicolumn{{7}}{{l}}{{\\textit{{{sec}}} ({len(d)} groups)}} \\\\\n")
        for r in d.itertuples():
            fh.write(f"{esc(r.pop).replace(chr(92) + '_', chr(92) + '_' + chr(92) + 'allowbreak{}')} & {esc(r.country)} & {f(r.median_bp) if r.median_bp > 0 else '--'} & {n(r.n_we)} & {n(r.n_world)} & {n(r.n_anc)} & {f(r.snps_ho)} \\\\\n")
print(g.groupby("section")[["n_we", "n_world", "n_anc"]].agg(["count", "sum"]))
