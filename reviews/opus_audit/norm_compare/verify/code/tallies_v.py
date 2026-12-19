# research/reviews/opus_audit/norm_compare/verify/code/tallies_v.py
"""N2 sign tallies (with and without the background-bound family) and N4 per-date/duplicate checks.

Uses my depth-scale share effects (results/adult_ub_depth_effects.tsv) and the unit's 22 offset variants
(their genotype_offsets_summary.tsv; my recomputation of 10 of those 22 agrees within 0.03, see README).
Per-library M8 IgG1 q0.01 and M6a for H3K27me3 / H3K27ac duplicates are recomputed from my counts.
"""
from pathlib import Path

import numpy as np
import pandas as pd

V = Path("/data2/codex/research/reviews/opus_audit/norm_compare/verify")
RES = V / "results"
UNIT = Path("/data2/codex/research/reviews/opus_audit/norm_compare/results")
sys_path = str(V / "code")
import sys
sys.path.insert(0, sys_path)
import analyze_v as A  # noqa: E402

eff = pd.read_csv(RES / "adult_ub_depth_effects.tsv", sep="\t").set_index("cls")["mean"]
off = pd.read_csv(UNIT / "genotype_offsets_summary.tsv", sep="\t")
off = off[(off.system == "adult") & (off.mark == "H2AK119ub")].set_index("method")["mean"]
rows = []
for fam, sel in [("all 22 variants", off.index), ("without M8 background bounds (13)", [m for m in off.index if not m.startswith("M8")])]:
    S = off.loc[sel]
    r = dict(set=fam, n=len(S), S_min=S.min(), S_max=S.max())
    for c in ["active", "DB_up", "ub_other", "flank", "quiet_inter", "quiet_genic", "me3_only", "DB_down", "hox"]:
        v = eff[c] + S
        r[f"{c}_min"] = v.min(); r[f"{c}_max"] = v.max(); r[f"{c}_n_neg"] = int((v < 0).sum())
    rows.append(r)
t = pd.DataFrame(rows)
t.to_csv(RES / "n2_tallies.tsv", sep="\t", index=False)
print(t.T.to_string())

# per-library background factors for duplicates (H3K27me3, H3K27ac) from my counts
coords = A.window_coords()
igg = None
out = []
for mark in ["H2AK119ub", "H3K27ac", "H3K27me3"]:
    sub, d = A.load("adult", mark)
    N = sub.N.to_numpy(float)
    M100 = np.vstack([x["b100k"] for x in d]).astype(float)
    rf100 = d[0]["rf100k"]
    if igg is None:
        igg = A.igg_100k(rf100.size)
    good = (rf100 >= 0.5) & (igg > np.quantile(igg[rf100 >= 0.5], 0.05))
    b, _ = A.bound(M100, igg, good, 0.01)
    far = np.array([int(x["far100"]) for x in d], dtype=float)
    sub["a_M8_IgG1_q0.01"] = -np.log2(b)
    sub["a_M6a"] = -np.log2(far / N)
    out.append(sub)
L = pd.concat(out)
L.to_csv(RES / "per_library_background_scales.tsv", sep="\t", index=False)
dup = []
for (mark, unit, g), x in L.groupby(["mark", "unit", "genotype"]):
    if len(x) == 2:
        dup.append(dict(mark=mark, unit=unit, genotype=g, libs=";".join(x.name),
                        diff_M8=float(np.diff(x["a_M8_IgG1_q0.01"])[0]), diff_M6a=float(np.diff(x["a_M6a"])[0])))
dup = pd.DataFrame(dup)
dup.to_csv(RES / "duplicate_background_diffs.tsv", sep="\t", index=False)
print(dup.to_string())
