# research/reviews/opus_audit/upstream/code/route_check.py
"""Audit check (upstream unit, item 1): three of the 12 adult H2AK119ub public-read parquets came from
NCBI's normalized SRA archive (Ctrl1, Mut2, Mut3) and nine from original FASTQs. The route differs by
genotype within three dates. Within 2024-07-25, Mut3 (normalized) and Mut4 (original) share date and
genotype; Ctrl3 and Ctrl4 (both original) give the same-route reference. Compare O1 class shares
(results/cre_counts_H2AK119ubLate.tsv, 'orig' columns = archived O1 counts) between these replicate pairs.
Output: results/route_check.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]


def main():
    df = pd.read_csv(OUT / "cre_counts_H2AK119ubLate.tsv", sep="\t").set_index("public_name")
    tot = df[[f"orig_{c}" for c in READABLE]].sum(axis=1)
    sh = pd.DataFrame({c: df[f"orig_{c}"] / tot for c in READABLE})
    rows = []
    for a, b, label in [("H2AK119ubLateMut3", "H2AK119ubLateMut4", "normalized_vs_original (mut, 2024-07-25)"),
                        ("H2AK119ubLateCtrl3", "H2AK119ubLateCtrl4", "original_vs_original (ctrl, 2024-07-25)"),
                        ("H2AK119ubLateMut5", "H2AK119ubLateMut6", "original_vs_original (mut, 2025-05-14)"),
                        ("H2AK119ubLateCtrl5", "H2AK119ubLateCtrl6", "original_vs_original (ctrl, 2025-05-14)")]:
        r = {"comparison": label, "a": a, "b": b}
        r.update({c: float(np.log2(sh.loc[a, c] / sh.loc[b, c])) for c in READABLE})
        r["max_abs"] = max(abs(r[c]) for c in READABLE)
        rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "route_check.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
