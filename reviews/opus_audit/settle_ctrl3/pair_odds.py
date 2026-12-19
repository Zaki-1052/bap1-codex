# research/reviews/opus_audit/settle_ctrl3/pair_odds.py
"""Within-pair odds ratios of Bap1 core vs flank counts (mutant over control) with
conditional-MLE 95% intervals, for the RING1B pairs (BAM reads) and the adult H2AK119ub
same-date pairs (fragments). A recombined fl/fl mutant should give an odds ratio near the
pooled retention of other marks (about 0.2-0.35); an intact allele gives about 1.
Pairs follow investigations/ub_composition/other_assays/results/library_enrichment.tsv:
RING1B p1 = 260810 index 1/2, p2 = 3/4, p3 = 5/6, p4 = 260430 index 9/10."""
from pathlib import Path
import pandas as pd
from scipy.stats.contingency import odds_ratio
H = Path(__file__).resolve().parent
b = pd.read_csv(H / "ring1b_bam_bap1_counts.tsv", sep="\t", skiprows=1).set_index("bam")
def row(name, mc, mf, cc, cf):
    r = odds_ratio([[mc, mf], [cc, cf]])
    lo, hi = r.confidence_interval(0.95)
    return {"pair": name, "mut_core": mc, "mut_flank": mf, "ctrl_core": cc, "ctrl_flank": cf,
            "odds_ratio": round(r.statistic, 3), "lo": round(lo, 3), "hi": round(hi, 3)}
rows = []
key = lambda i: [k for k in b.index if f"_index_{i}_" in k][0]
for name, c, m in [("RING1B p1 (260810 idx1 vs idx2, Ring1Bmut1)", 1, 2), ("RING1B p2 (idx3 vs idx4, Ring1Bmut2)", 3, 4),
                   ("RING1B p3 (idx5 vs idx6, Ring1Bmut3)", 5, 6), ("RING1B p4 (260430 idx9 vs idx10, Ring1Bmut4)", 9, 10)]:
    rows.append(row(name, b.loc[key(m), "q30_core"], b.loc[key(m), "q30_flank"], b.loc[key(c), "q30_core"], b.loc[key(c), "q30_flank"]))
f = pd.read_csv(H / "bap1_floxed_coverage.tsv", sep="\t").set_index("library")
g = lambda n: (int(f.loc[n, "core"]), int(f.loc[n, "flank"]))
for name, a, c in [("H2AK119ub Ctrl3 vs Ctrl4 (same date 2024-07-25)", "H2AK119ubLateCtrl3", "H2AK119ubLateCtrl4"),
                   ("H2AK119ub Ctrl3 vs other five controls", "H2AK119ubLateCtrl3", None),
                   ("H2AK119ub Mut3+Mut4 vs Ctrl4 (2024-07-25)", None, "H2AK119ubLateCtrl4")]:
    if a and c:
        rows.append(row(name, *g(a), *g(c)))
    elif a:
        others = [n for n in f.index if n.startswith("H2AK119ubLateCtrl") and n != a]
        rows.append(row(name, *g(a), int(f.loc[others, "core"].sum()), int(f.loc[others, "flank"].sum())))
    else:
        rows.append(row(name, *[sum(x) for x in zip(g("H2AK119ubLateMut3"), g("H2AK119ubLateMut4"))], *g(c)))
out = pd.DataFrame(rows)
out.to_csv(H / "pair_odds.tsv", sep="\t", index=False)
print(out.to_string(index=False))
