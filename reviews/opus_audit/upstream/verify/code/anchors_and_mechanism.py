# research/reviews/opus_audit/upstream/verify/code/anchors_and_mechanism.py
"""(a) Exact differences between my recomputed 'half'/'withcre' values and the archived O1/O3 anchors,
plus the archive file times. (b) Test of the offset mechanism for the O2 control developmental bias:
recompute the O2 summary from the cached half-pair P12 counts with a 0.25-count offset on P12 libraries
(full-pair equivalent of 0.5 if counts were exactly halved) and compare with the full-pair result."""
import os, sys, datetime
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
import o2_recompute as o2  # my own module in this folder

I = "/data2/codex/research/investigations/ub_composition/"
for p in [I + "results/date_effects.tsv", I + "compartment/summary.tsv", I + "compartment/matched_contrasts.tsv",
          "/data2/codex/research/investigations/temporal_order/results/heldout_summary.tsv"]:
    print("mtime", datetime.datetime.utcfromtimestamp(os.path.getmtime(p)).isoformat(), p)
s = pd.read_csv(I + "compartment/summary.tsv", sep="\t")
a = float(s[(s.table == "quiet_by_dist") & (s.mark == "ub") & (s.age == "adult") & (s.dist == ">500kb")]["mean"].iloc[0])
m = pd.read_csv("results/cre_date_effects.tsv", sep="\t")
mine = float(m[m["mode"] == "withcre"].quiet_far.mean())
print("O3 quiet>500kb archived %.12f mine %.12f diff %.2e" % (a, mine, abs(a - mine)))
mc = pd.read_csv(I + "compartment/matched_contrasts.tsv", sep="\t")
r = pd.read_csv("results/ring1b_matched_summary.tsv", sep="\t").set_index(["focal", "kind"])
for f in ["me3_only", "active"]:
    av = float(mc[(mc.mark == "ring1b") & (mc.pc == "all") & (mc.focal == f)]["mean"].iloc[0])
    print("O3 RING1B matched %s archived %.12f mine(half) %.12f diff %.2e" % (f, av, r.loc[(f, "half"), "mean"], abs(av - r.loc[(f, "half"), "mean"])))

# (b) offset mechanism
allc = pd.read_parquet("/data2/codex/work/scratch/opus_audit/upstream_verify/o2_counts.parquet")
tots = pd.read_csv("/data2/codex/work/scratch/opus_audit/upstream_verify/o2_counts_tot.tsv", sep="\t", index_col=0).iloc[:, 0].to_dict()
libs = o2.library_table()
C = pd.DataFrame({n: (allc[n] if a == "adult" else allc[f"{n}|half"]) for n, a in zip(libs.name, libs.age)})
tot = {n: (tots[n] if a == "adult" else tots[f"{n}|half"]) for n, a in zip(libs.name, libs.age)}
off = pd.Series({n: (0.5 if a == "adult" else 0.25) for n, a in zip(libs.name, libs.age)})
# summarize() adds 0.5 to every column; pass C - 0.25 for P12 columns to obtain an effective 0.25 offset there
C2 = C.astype(float).copy()
for n, a in zip(libs.name, libs.age):
    if a == "P12":
        C2[n] = C2[n] - 0.25
S, _ = o2.summarize(C2, tot, libs)
full = pd.read_csv("results/o2/o2_summary_full.tsv", sep="\t", index_col=0)
half = pd.read_csv("results/o2/o2_summary_half.tsv", sep="\t", index_col=0)
cols = ["p12_ub", "p12_ac", "ctrl_dev_ub", "ctrl_dev_ac"]
out = pd.concat({"half_0.5": half[cols], "half_0.25": S[cols], "full_0.5": full[cols]}, axis=1)
out.to_csv("results/o2/o2_offset_mechanism.tsv", sep="\t")
pd.set_option("display.width", 220)
print(out.round(4).to_string())
