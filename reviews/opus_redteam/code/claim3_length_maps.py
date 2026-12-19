# research/reviews/opus_redteam/code/claim3_length_maps.py
"""1 Mb quiet H2AK119ub maps built separately from subnucleosomal (<120 bp), mononucleosomal (120-250 bp) and
longer fragments (no Cre exclusion; normalised within length class). If the megabase map were a digestion
artifact it should differ by fragment class and flip with the sign of the per-date digestion difference."""
import itertools
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import pearsonr
S = Path("/data2/codex/work/scratch/opus/redteam")
m = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
m = m[m.public_name.str.startswith("H2AK119ubLate")]
m["genotype"] = np.where(m.public_name.str.contains("Mut"), "mut", "ctrl")
C = {s: pd.read_csv(S / f"counts/mb_{s}.tsv.gz", sep="\t").set_index(["chrom", "mb"]) for s in m.run_accession}
inv = pd.read_csv("/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz", sep="\t")
idx = inv[(inv.mark == "H2AK119ubLate") & (inv.quiet_bp >= 200_000)].pivot_table(index=["chrom", "mb"], columns="date", values="lr").dropna()
maps = {}
for col in ["quiet", "quiet_sub", "quiet_mono", "quiet_di"]:
    for d, g in m.groupby("collection_date"):
        x = {gt: sum(C[s][col] for s in g[g.genotype == gt].run_accession) for gt in ("mut", "ctrl")}
        maps[(col, d)] = (np.log2((x["mut"] + 0.5) / x["mut"].sum()) - np.log2((x["ctrl"] + 0.5) / x["ctrl"].sum())).reindex(idx.index)
M = pd.DataFrame(maps)
mean_all = idx.mean(axis=1)
for col in ["quiet", "quiet_sub", "quiet_mono", "quiet_di"]:
    sub = M[col]
    rs = [pearsonr(sub[a], sub[b])[0] for a, b in itertools.combinations(sub.columns, 2)]
    print(f"{col}: r with investigator mean map {pearsonr(sub.mean(axis=1), mean_all)[0]:.3f}; between-date r range {min(rs):.2f}-{max(rs):.2f}")
print("cross-class, mean maps: r(sub, mono) =", round(pearsonr(M['quiet_sub'].mean(axis=1), M['quiet_mono'].mean(axis=1))[0], 3),
      "; r(sub on dates A, mono on dates B):",
      ", ".join(f"{a}|{b}:{pearsonr(M['quiet_sub'][list(a)].mean(axis=1), M['quiet_mono'][list(b)].mean(axis=1))[0]:.2f}"
                for a in itertools.combinations(idx.columns, 2) for b in [tuple(x for x in idx.columns if x not in a)] if idx.columns[0] in a))
M.columns = [f"{a}|{b}" for a, b in M.columns]
M.round(4).to_csv("/data2/codex/research/reviews/opus_redteam/results/claim3_length_class_maps.tsv.gz", sep="\t")
