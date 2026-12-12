"""Stage figures: Fig 5 inputs from per-replicate graph results.
 A: example topologies (graphs.json; layout port of fig5_graphs/work/panelA_prep.py), one graph per number of pulses
 B: F2 / F3 / F4 NRMSE per depth pooled over pulses (median and quartiles), q = Q (F4: all 15 four-population statistics)
 C: F2 error relative to ADMIXTOOLS 2 vs the number of PCs q (depth x method medians and quartiles); also written against q - q_edge
 Supplementary figure: B and C split by the number of admixture pulses k (graphs_by_pulse_{B,C}.csv)"""
import json, itertools, pandas as pd, numpy as np
sn = snakemake; O = sn.params.out
G = json.load(open(sn.input.graphs))
want = {0: 1, 1: 1, 2: 4}; seg = []; lab = []; pul = []
def layout(g, flips):
    ch = {n: (c[::-1] if flips[i] else c) for i, (n, c) in enumerate(sorted(g["children"].items()))}; order = []
    def dfs(n):
        if n in ch: [dfs(c) for c in ch[n]]
        else: order.append(n)
    dfs(g["root"]); x = {n: i + 1 for i, n in enumerate(order)}
    def X(n):
        if n not in x: x[n] = sum(X(c) for c in ch[n]) / len(ch[n])
        return x[n]
    X(g["root"]); return x, order, ch
for k in sorted({g["k"] for g in G}):
    cand = [g for g in G if g["k"] == k]; gid = want.get(k, 1); g = ([x for x in cand if x["gid"] == gid] or cand[:1])[0]
    age, par = g["age"], g["parent"]
    best = min(itertools.product([0, 1], repeat=len(g["children"])), key=lambda f: sum(abs(layout(g, f)[0][p["source"]] - layout(g, f)[0][p["target"]]) for p in g["pulses"]))
    x, order, ch = layout(g, best); tag = f"{k} pulse{'s' if k != 1 else ''}"
    for n in age:
        if n in par: seg.append(dict(panel=tag, k=k, gid=g["gid"], x=x[n], xend=x[n], y=age[n], yend=age[par[n]]))
    for n, cs in ch.items(): seg.append(dict(panel=tag, k=k, gid=g["gid"], x=min(x[c] for c in cs), xend=max(x[c] for c in cs), y=age[n], yend=age[n]))
    for n in order: lab.append(dict(panel=tag, k=k, gid=g["gid"], x=x[n], y=0, label=n.replace("pop", "")))
    for p in g["pulses"]: pul.append(dict(panel=tag, k=k, gid=g["gid"], x=x[p["source"]], xend=x[p["target"]], y=p["time"], w=round(p["weight"], 2), source=p["source"], target=p["target"]))
pd.DataFrame(seg).to_csv(O + "fig5_data_A_segments.csv", index=False); pd.DataFrame(lab).to_csv(O + "fig5_data_A_leaves.csv", index=False); pd.DataFrame(pul).to_csv(O + "fig5_data_A_pulses.csv", index=False)
M = pd.concat([pd.read_csv(f) for f in sn.input.metrics]); S = pd.concat([pd.read_csv(f) for f in sn.input.qsweep])
M.to_csv(O + "graphs_metrics_per_replicate.csv", index=False)
L = M.melt(id_vars=["depth", "k", "gid", "rid", "method"], value_vars=["f2_nrmse", "f3_nrmse", "f4_nrmse"], var_name="stat", value_name="err")
B = L.groupby(["stat", "depth", "method"]).err.agg(n="size", median="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75)).reset_index()
B.to_csv(O + "fig5_data_B_pooled.csv", index=False)
S["dq"] = S.q - S.q_edge; S["rel_at2"] = S.f2_nrmse / S.at2_nrmse
C = S[(S.dq >= -4) & (S.dq <= 20)].groupby(["depth", "method", "dq"]).agg(n=("rel_at2", "size"), med_rel=("rel_at2", "median"), q25=("rel_at2", lambda v: v.quantile(.25)),
      q75=("rel_at2", lambda v: v.quantile(.75)), med_nrmse=("f2_nrmse", "median"), med_ratio=("f2_ratio", "median")).reset_index()
C.to_csv(O + "fig5_data_C_error_vs_q_minus_edge.csv", index=False)
Cq = S[(S.q >= 1) & (S.q <= 20)].groupby(["depth", "method", "q"]).agg(n=("rel_at2", "size"), med_rel=("rel_at2", "median"), q25=("rel_at2", lambda v: v.quantile(.25)),
      q75=("rel_at2", lambda v: v.quantile(.75)), med_nrmse=("f2_nrmse", "median"), med_ratio=("f2_ratio", "median")).reset_index()
Cq.to_csv(O + "fig5_data_C_error_vs_q.csv", index=False)

qe = S.drop_duplicates(["depth", "k", "gid", "rid"])[["depth", "k", "gid", "rid", "q_edge"]]
pd.concat([qe.groupby("depth").q_edge.agg(median="median", min="min", max="max", n="size").reset_index(),
           pd.DataFrame([dict(depth="all", median=qe.q_edge.median(), min=qe.q_edge.min(), max=qe.q_edge.max(), n=len(qe))])]).to_csv(O + "graphs_qedge.csv", index=False)

# ---------------------------------------------------------------- Supplementary figure: B, C, D split by the number of pulses
Bk = L.groupby(["k", "stat", "depth", "method"]).err.agg(n="size", median="median", q25=lambda v: v.quantile(.25), q75=lambda v: v.quantile(.75)).reset_index()
Bk.to_csv(O + "graphs_by_pulse_B.csv", index=False)
Ck = S[(S.q >= 1) & (S.q <= 20)].groupby(["k", "depth", "method", "q"]).agg(n=("rel_at2", "size"), med_rel=("rel_at2", "median"), q25=("rel_at2", lambda v: v.quantile(.25)),
      q75=("rel_at2", lambda v: v.quantile(.75))).reset_index()
Ck.to_csv(O + "graphs_by_pulse_C.csv", index=False)
qek = qe.groupby(["k", "depth"]).q_edge.median().rename("median").reset_index(); qek.to_csv(O + "graphs_by_pulse_qedge.csv", index=False)
