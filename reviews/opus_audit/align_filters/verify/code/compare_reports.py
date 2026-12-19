# research/reviews/opus_audit/align_filters/verify/code/compare_reports.py
# Compare real-DiffBind harness call sets (FDR<0.05) with the lab's archived results by exact coordinates:
# counts, up/down, overlap, Jaccard, sign disagreements among shared calls, and Spearman of Fold on shared rows.
# Usage: python compare_reports.py LAB_RESULTS.txt NAME=HARNESS_report.tsv.gz [...]
import sys, gzip
import pandas as pd
from scipy.stats import spearmanr

def load(p):
    d = pd.read_csv(p, sep="\t")
    d["key"] = d.seqnames.astype(str) + ":" + d.start.astype(str) + "-" + d.end.astype(str)
    return d.set_index("key")

lab = load(sys.argv[1]); ls = lab[lab.FDR < 0.05]
print(f"lab: rows {len(lab)}, calls {len(ls)} (up {(ls.Fold > 0).sum()}, down {(ls.Fold < 0).sum()})")
for arg in sys.argv[2:]:
    name, p = arg.split("=", 1)
    h = load(p); hs = h[h.FDR < 0.05]
    sh = ls.index.intersection(hs.index)
    disagree = int((ls.loc[sh, "Fold"] > 0).ne(hs.loc[sh, "Fold"] > 0).sum())
    rows = lab.index.intersection(h.index)
    rho = spearmanr(lab.loc[rows, "Fold"], h.loc[rows, "Fold"]).correlation
    j = len(sh) / len(ls.index.union(hs.index))
    print(f"{name}: rows {len(h)} (shared with lab {len(rows)}), calls {len(hs)} (up {(hs.Fold > 0).sum()}, down {(hs.Fold < 0).sum()}), "
          f"shared calls {len(sh)}, Jaccard {j:.3f}, sign disagreements {disagree}, Spearman Fold {rho:.4f}")
