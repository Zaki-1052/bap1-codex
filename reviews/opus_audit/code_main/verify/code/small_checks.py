# research/reviews/opus_audit/code_main/verify/code/small_checks.py
"""Small saved checks (verifier of unit code_main):
1. level_strata.tsv: mean over the two splits of ac_eff / ub_eff_heldout by control-H3K27ac decile (CM-F4).
2. Control H3K27ac consensus peaks are non-overlapping (assumption of verify_temporal.recount).
3. PC1 table: no NaN in adult_ctrl / P13_ctrl on autosomes; count of clean==False (CM-N1 context).
4. RING1B Opus half-pair files vs polycomb all-pair files: whole-file row ratios (containment mapping
   from verify_matched_fullpairs_libraries.tsv)."""
from datetime import datetime, timezone
import numpy as np, pandas as pd, pyarrow.parquet as pq
print("start", datetime.now(timezone.utc).isoformat())
D = pd.read_csv("/data2/codex/research/investigations/temporal_order/results/level_strata.tsv", sep="\t")
print("1. level_strata ctrl_ac_level deciles (mean of 2 splits):")
print(D[D.stratifier == "ctrl_ac_level"].groupby("q")[["ub_eff_heldout", "ac_eff"]].mean().round(4).to_string())
p = pd.read_csv("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
p = p[p.c.isin([f"chr{i}" for i in range(1, 20)])].sort_values(["c", "s"])
ov = sum(int((g.s.to_numpy()[1:] < g.e.to_numpy()[:-1]).sum()) for _, g in p.groupby("c"))
print("2. autosomal K27ac_ctrl peaks", len(p), "overlapping adjacent pairs", ov)
pc = pd.read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet", columns=["chrom", "adult_ctrl", "P13_ctrl", "clean"])
pc = pc[pc.chrom.isin([f"chr{i}" for i in range(1, 20)])]
print("3. PC1 autosomal rows", len(pc), "NaN adult", int(pc.adult_ctrl.isna().sum()), "NaN P13", int(pc.P13_ctrl.isna().sum()), "clean False", int((~pc.clean).sum()))
M = pd.read_csv("results/matched_fullpairs_libraries.tsv", sep="\t")
M = M[M.mark == "ring1b"]
print("4. RING1B half/full row ratios:")
for _, r in M.iterrows():
    h, f = pq.read_metadata(r.half).num_rows, pq.read_metadata(r.full).num_rows
    print("  ", r["name"], r.full.split("/")[-1], h, f, round(h / f, 5))
print("end", datetime.now(timezone.utc).isoformat())
