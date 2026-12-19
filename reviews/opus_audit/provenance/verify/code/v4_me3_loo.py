# /data2/codex/research/reviews/opus_audit/provenance/verify/code/v4_me3_loo.py
# Verifier check for PROV-5. Recompute the adult H3K27me3 domain-minus-quiet mean from Opus's own tables,
# with and without the 2024-07-25 pair (whose control, H3K27me3LateCtrl2, carries the Math1-Cre footprint),
# and put that change beside ordinary leave-one-pair-out / leave-one-date-out variation.
# Inputs (read-only):
#   other_assays/results/pair_table.tsv  (4 adult H3K27me3 pairs; column me3_only_minus_quiet, active, ...)
#   results/me3_selection_check.tsv      (3 collection dates; domain_minus_quiet per region set)
import datetime, pandas as pd, numpy as np
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
P = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/pair_table.tsv", sep="\t")
P = P[(P.assay == "H3K27me3_adult") & (P.route == "pairs")].set_index("unit")
for col in ["me3_only_minus_quiet", "active", "ov_up", "ub_other", "me3_only", "quiet"]:
    v = P[col]
    loo = {u: v.drop(u).mean() for u in v.index}
    print(f"{col}: per pair {v.round(4).to_dict()}")
    print(f"   mean all 4 = {v.mean():.4f}; without 2024-07-25_p2 = {v.drop('2024-07-25_p2').mean():.4f} "
          f"(relative change {(v.drop('2024-07-25_p2').mean() / v.mean() - 1) * 100:+.1f}%)")
    print(f"   leave-one-out means: " + ", ".join(f"{u}->{m:.4f}" for u, m in loo.items())
          + f"; LOO range {min(loo.values()):.4f} to {max(loo.values()):.4f}; n negative without p2 = {(v.drop('2024-07-25_p2') < 0).sum()}/3")
S = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/me3_selection_check.tsv", sep="\t")
print("\nme3_selection_check (unit = collection date):")
for k, s in S.groupby("set"):
    v = s.set_index("date").domain_minus_quiet
    print(f"  {k}: dates {v.round(4).to_dict()}; mean 3 dates {v.mean():.4f}; without 2024-07-25 {v.drop('2024-07-25').mean():.4f} "
          f"({(v.drop('2024-07-25').mean() / v.mean() - 1) * 100:+.1f}%); LOO range "
          f"{min(v.drop(d).mean() for d in v.index):.4f} to {max(v.drop(d).mean() for d in v.index):.4f}")
