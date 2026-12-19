# research/reviews/opus_audit/meth_result5/code/check_63_states.py
"""Check the peak-level chromatin-state reproduction against the archived
section 63 subsample (63_cluster_assignments.tsv, 5,000 significant peaks)."""
import pandas as pd
from common import LAB_TABLES, STATES, write
lab = pd.read_csv(LAB_TABLES / "63_cluster_assignments.tsv", sep="\t")
g = pd.read_csv(STATES / "gst_peaks_states.tsv.gz", sep="\t")
j = lab.merge(g, left_on=["Chr", "Start", "End"], right_on=["chr", "start", "end"], how="left",
              suffixes=("_lab", "_audit"))
print("subsample peaks", len(lab), "matched", j["chr"].notna().sum())
print("mecp2_class agree", (j.mecp2_class_lab == j.mecp2_class_audit).sum())
print("chromatin_state agree", (j.chromatin_state_lab == j.chromatin_state_audit).sum())
ct = pd.crosstab(j.chromatin_state_lab, j.chromatin_state_audit)
print(ct)
pc = {"Repressed_Promoter", "Polycomb", "Bivalent_Promoter"}
s = lab.assign(pc=lab.chromatin_state.isin(pc)).groupby("mecp2_class").pc.agg(["sum", "count", "mean"])
print(s)
out = s.reset_index().rename(columns={"sum": "n_polycomb_like", "count": "n", "mean": "fraction"})
write(out, "p3_section63_subsample_polycomb_share.tsv")
cl = lab.assign(pc=lab.chromatin_state.isin(pc)).groupby(["cluster", "mecp2_class"]).pc.agg(["sum", "count"]).reset_index()
write(cl, "p3_section63_clusters_polycomb.tsv"); print(cl)
