# research/reviews/opus_audit/offset_marks/code/build_joint_sets.py
"""Alternative run memberships for sets whose plotted tracks do not share one p99 on the audited set.
The lab's run membership is unrecorded; these are hypotheses tested by p99 identity under the joint bin set.
  gst_adult_all16  : adult GST 250724 + 250917 + 260404 (all written 2026-06-12 18:2x)
  gst_260404_all6  : P12 + adult GST 260404 (same sequencing run)
  ctcf_NEB, ctcf_PCI : each CTCF preparation pair alone (both controls have rnorm/base ~ 1)"""
import sys
import pandas as pd
S = pd.read_csv(sys.argv[1], sep="\t", dtype=str).fillna("")
groups = {"gst_adult_all16": ["adult_gst_250724", "adult_gst_250917", "adult_gst_260404"],
          "gst_260404_all6": ["P12_gst", "adult_gst_260404"]}
out = []
for g, members in groups.items():
    x = S[S.set_id.isin(members)].copy(); x["set_id"] = g; out.append(x)
for b in ("NEB", "PCI"):
    x = S[(S.set_id == "adult_ctcf") & (S.batch == b)].copy(); x["set_id"] = f"ctcf_{b}"; out.append(x)
J = pd.concat(out); J.to_csv(sys.argv[2], sep="\t", index=False)
print(J.groupby("set_id").size())
