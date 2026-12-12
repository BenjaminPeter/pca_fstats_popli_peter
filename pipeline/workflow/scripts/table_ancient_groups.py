#!/usr/bin/env python3
"""Supplementary table of the ancient groups of the expanded Human Origins panel (AADR v66.p1), ordered by median date.
usage: table_ancient_groups.py PANELS/summary_ancx.csv OUT.csv OUT.tex   (rows of the longtable body; the caption and header stay in the .tex)"""
import sys, pandas as pd
s = pd.read_csv(sys.argv[1]).sort_values(["median_bp", "pop"], ascending=[False, True])
s[["pop", "country", "median_bp", "n", "snps_ho"]].to_csv(sys.argv[2], index=False)
fmt = lambda x: f"{int(round(x)):,}"
with open(sys.argv[3], "w") as fh:
    for r in s.itertuples(): fh.write(f"{r.pop.replace('_', chr(92) + '_')} & {r.country} & {fmt(r.median_bp)} & {int(r.n)} & {fmt(r.snps_ho)} \\\\\n")
