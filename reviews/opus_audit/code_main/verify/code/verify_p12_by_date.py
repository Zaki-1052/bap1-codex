# research/reviews/opus_audit/code_main/verify/code/verify_p12_by_date.py
"""CM-F1 check of the per-date P12 canonical values (p12_by_date.py definition: groups on all adult dates,
base_ok), original half-pair counts vs all-pair counts recounted with verify_temporal.recount."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from verify_temporal import recount, load_peaks, R, LAB, FULL, CH, log
C0 = pd.read_csv(R / "peak_counts.tsv.gz", sep="\t", index_col=0)
L0 = pd.read_csv(R / "libraries.tsv", sep="\t", dtype={"date": str})
E = pd.read_csv(R / "element_effects.tsv.gz", sep="\t", index_col=0)
peaks = load_peaks(); z = np.load(LAB); lab = {f"chr{c}": z[f"lab_chr{c}"] for c in CH}
C1, L1 = C0.copy(), L0.copy()
log("start")
for n in L0[L0.age == "P12"].name:
    c, r = recount(FULL["ub" if n.startswith("H2AK") else "ac"] / f"{n}.parquet", peaks, lab)
    C1[n] = c.reindex(C0.index); L1.loc[L1.name == n, "readable_total"] = r
C1.to_csv(sys.argv[1] + "_p12_full_counts.tsv.gz", sep="\t")
g = {"canonical": (E.adult_ub >= 0.5) & (E.adult_ac <= -0.5), "ubUp_acFlat": (E.adult_ub >= 0.5) & (E.adult_ac.abs() < 0.15),
     "acDown_ubFlat": (E.adult_ac <= -0.5) & (E.adult_ub.abs() < 0.15), "neither": (E.adult_ub.abs() < 0.15) & (E.adult_ac.abs() < 0.15)}
rows = []
for tag, C, L in [("original", C0, L0), ("all_pairs", C1, L1)]:
    cpm = (C + 0.5) / L.set_index("name").readable_total * 1e6
    for mark in ["ub", "ac"]:
        s = L[(L.mark == mark) & (L.age == "P12")]
        for d, gg in s.groupby("date"):
            eff = np.log2(cpm[gg[gg.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[gg[gg.genotype == "ctrl"].name].mean(axis=1))
            for k, m in g.items():
                rows.append({"tag": tag, "mark": mark, "date": d, "group": k, "effect": eff[m & E.base_ok].mean()})
D = pd.DataFrame(rows); D.to_csv(sys.argv[1] + "_p12_by_date.tsv", sep="\t", index=False)
print(D.pivot_table(index=["group", "mark", "date"], columns="tag", values="effect").round(4).to_string())
log("end")
