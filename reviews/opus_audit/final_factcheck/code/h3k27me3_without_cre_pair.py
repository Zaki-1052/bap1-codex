# research/reviews/opus_audit/final_factcheck/code/h3k27me3_without_cre_pair.py
"""Adult H3K27me3 domain-share change with and without the 2024-07-25 pair.

The 2024-07-25 control (H3K27me3LateCtrl2) is the Cre-positive control.
Reads other_assays/results/unit_effects.tsv (route 'pairs', dedup 'unique')
and prints the H3K27me3-only domain share change and domain-minus-quiet,
by pair and by date, with and without that pair or date.
Run from /data2/codex/research.
"""
import pandas as pd

SRC = "investigations/ub_composition/other_assays/results/unit_effects.tsv"
d = pd.read_csv(SRC, sep="\t")
d = d[(d.assay == "H3K27me3_adult") & (d.route == "pairs") & (d.dedup == "unique")]
assert len(d) == 7, len(d)  # 3 date units + 4 pair units

for unit_type in ["pair", "date"]:
    u = d[d.unit_type == unit_type].set_index("unit")
    keep = [i for i in u.index if not i.startswith("2024-07-25")]
    assert len(keep) == len(u) - 1
    for col in ["me3_only", "me3_only_minus_quiet"]:
        print(f"{unit_type:4s} {col:22s} all {u[col].mean():+.3f}  "
              f"without 2024-07-25 {u.loc[keep, col].mean():+.3f}  "
              f"(n {len(u)} -> {len(keep)})")
