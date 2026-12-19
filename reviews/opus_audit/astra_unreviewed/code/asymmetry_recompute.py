# research/reviews/opus_audit/astra_unreviewed/code/asymmetry_recompute.py
"""Blind L1 recomputation of asymmetry headline numbers from the retained arm-interval tables
(work/retained/asymmetry/chrN.parquet: one row per center x band x side with per-library
relative signal and per-pool DNA means).
Definitions (asymmetry/README.md):
- eligible: lineage (external atlas) centers with >=3 common CpGs and no N in each arm (ns == 0).
- per split: change = log2(mean mut signal + 0.25) - log2(mean ctrl signal + 0.25) in an arm;
  asymmetry = right change - left change. Split correlation = Pearson r between splits A and B.
  ub split A = replicates 1,3,4; split B = 2,5,6 (asymmetry/results/splits.tsv).
- orientation (unbalanced): top fifth of |asym| in split A; oriented DNA contrast = selected
  side minus other side of adult (mut - ctrl), per batch; control imbalance in classified sum.
"""
import numpy as np, pandas as pd, pyarrow.parquet as pq
R = "/data2/codex/research/investigations"; W = "/data2/codex/work/retained/asymmetry"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
sp = pd.read_csv(f"{R}/asymmetry/results/splits.tsv", sep="\t")
ub = sp[sp["mark"] == "ub"]
cols_ub = list(ub.track)
dna = []
for g in ["ctrl", "mut"]:
    for s in ["F", "F-B2", "M", "M-B2"]:
        dna += [f"evoC-Bap1-{g}-{s}_mc", f"evoC-Bap1-{g}-{s}_hmc"]
meta = ["reference", "center", "id", "side", "band", "ncg", "ns"]
frames = []
for i in range(1, 20):
    t = pq.read_table(f"{W}/chr{i}.parquet", columns=meta + cols_ub + dna).to_pandas()
    t = t[t.reference == "lineage"]
    t["chrom"] = f"chr{i}"
    frames.append(t)
d = pd.concat(frames, ignore_index=True)
print("DNA scale check (max mc):", d[dna[0]].max())
def split_change(df, split):
    c = list(ub[(ub.split == split) & (ub.condition == "ctrl")].track)
    m = list(ub[(ub.split == split) & (ub.condition == "mut")].track)
    return np.log2(df[m].mean(1) + .25) - np.log2(df[c].mean(1) + .25)
rows = []; orient = []
for band, g in d.groupby("band"):
    L = g[g.side == "L"].set_index(["chrom", "id"]); Rr = g[g.side == "R"].set_index(["chrom", "id"])
    idx = L.index.intersection(Rr.index); L = L.loc[idx]; Rr = Rr.loc[idx]
    ok = (L.ncg >= 3) & (Rr.ncg >= 3) & (L.ns == 0) & (Rr.ns == 0)
    L = L[ok]; Rr = Rr[ok]
    aA = split_change(Rr, "A") - split_change(L, "A")
    aB = split_change(Rr, "B") - split_change(L, "B")
    rows.append(dict(band=band, eligible=int(ok.sum()), r_AB=np.corrcoef(aA, aB)[0, 1]))
    # orientation on split A, top fifth
    k = int(round(0.2 * len(aA)))
    top = aA.abs().sort_values(ascending=False).index[:k]
    sgn = np.sign(aA.loc[top])
    for batch, sfx in [("b1", ["F", "M"]), ("b2", ["F-B2", "M-B2"])]:
        def eff(arm, form):
            return np.mean([arm[f"evoC-Bap1-mut-{s}_{form}"] - arm[f"evoC-Bap1-ctrl-{s}_{form}"] for s in sfx], axis=0)
        def ctrl(arm, form):
            return np.mean([arm[f"evoC-Bap1-ctrl-{s}_{form}"] for s in sfx], axis=0)
        out = dict(band=band, batch=batch, selected=k)
        for form in ["mc", "hmc"]:
            diff = pd.Series(eff(Rr.loc[top], form) - eff(L.loc[top], form), index=top) * sgn
            out[f"oriented_{form}"] = diff.mean()
            cd = pd.Series(ctrl(Rr.loc[top], form) - ctrl(L.loc[top], form), index=top) * sgn
            out[f"ctrl_imbalance_{form}"] = cd.mean()
        out["oriented_sum"] = out["oriented_mc"] + out["oriented_hmc"]
        out["ctrl_imbalance_sum"] = out["ctrl_imbalance_mc"] + out["ctrl_imbalance_hmc"]
        orient.append(out)
res = pd.DataFrame(rows); ori = pd.DataFrame(orient)
res.to_csv(f"{OUT}/asymmetry_split_r.tsv", sep="\t", index=False, float_format="%.4f")
ori.to_csv(f"{OUT}/asymmetry_oriented_unbalanced.tsv", sep="\t", index=False, float_format="%.4f")
print(res.round(3).to_string()); print(ori.round(3).to_string())
