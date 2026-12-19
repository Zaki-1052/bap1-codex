# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/evoc_subwindow.py
"""Verifier (G3): adult evoC retention when the core is restricted to the EM core span
(1-based 31,254,033-31,256,538, i.e. EM feature rows wholly inside the core) versus the 3'
remainder of the core (31,256,539-31,256,791, exon 12 region next to the intron-12 loxP)."""
import sys
import pandas as pd
r = pd.read_csv(sys.argv[1], sep="\t")
a = r[r.stage == "adult"].copy()
a["label"] = a.library.str.contains("-ctrl-").map({True: "control", False: "mutant"})
a.loc[(a.window == "core") & (a.pos <= 31256538), "sub"] = "core_EMspan"
a.loc[(a.window == "core") & (a.pos > 31256538), "sub"] = "core_3prime"
a.loc[a.window == "flank", "sub"] = "flank"
t = a.groupby(["library", "label", "sub"]).num_total.sum().unstack("sub")
print("CpG rows per sub-window (control coverage):", a[a.label == "control"].groupby("sub").pos.nunique().to_dict())
out = []
for lib, row in t.iterrows():
    ref = t[(t.index.get_level_values("label") == "control") & (t.index.get_level_values("library") != lib[0])]
    d = {"library": lib[0], "label": lib[1]}
    for s in ["core_EMspan", "core_3prime"]:
        d[s] = (row[s] / row["flank"]) / (ref[s].sum() / ref["flank"].sum())
        d[s + "_n"] = int(row[s])
    out.append(d)
print(pd.DataFrame(out).to_string(index=False, float_format=lambda x: f"{x:.3f}"))
