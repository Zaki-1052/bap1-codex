# research/reviews/opus_audit/gst_young/verify/code/fc_vs_lab.py
"""Validate the featureCounts matrix against the lab's own DiffBind raw counts (recovered by lab_counts.py) for
the 14 adult 7 v 7 libraries on the autosomal adult regions: sum ratio, fraction of identical region counts,
correlation. Also compares featureCounts autosomal totals with the auditor's aut_frag_q15 and DiffBind libsize."""
from pathlib import Path
import numpy as np, pandas as pd
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young_verify")
RES = Path(__file__).resolve().parents[1] / "results"
fc = pd.read_csv(SCR / "fc_adult_autosomal.tsv.gz", sep="\t").set_index("Geneid")
lab = pd.read_csv(SCR / "lab_adult_raw_counts.tsv.gz", sep="\t").set_index("GeneID").loc[fc.index]
L = pd.read_csv(RES / "fc_libraries.tsv", sep="\t", dtype={"run": str})
aud = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_young/results/library_table.tsv", sep="\t", dtype={"batch": str})
name = {"S47ctrl1": "a250724_ctrl1", "S48mut1": "a250724_mut1", "S49ctrl2": "a250724_ctrl2", "S50mut2": "a250724_mut2"}
for i in range(1, 6):
    name[f"S{2*i-1}ctrl{i}"] = f"a250917_ctrl{i}"; name[f"S{2*i}mut{i}"] = f"a250917_mut{i}"
rows = []
for s, f in name.items():
    a, b = lab[s].values, fc[f].values
    rows.append(dict(lab_lib=s, fc_lib=f, lab_sum=int(a.sum()), fc_sum=int(b.sum()), ratio=b.sum()/a.sum(),
                     frac_identical=float((a == b).mean()), frac_within1=float((np.abs(a-b) <= 1).mean()),
                     pearson_log=float(np.corrcoef(np.log1p(a), np.log1p(b))[0, 1])))
X = pd.DataFrame(rows); print(X.to_string())
X.to_csv(RES / "fc_vs_lab_counts.tsv", sep="\t", index=False)
# totals
aud["key"] = aud.track.str.replace("adult_gst_", "a").str.replace("_250724_", "_250724_")
def akey(t):
    st, _, g, b, r = t.split("_")
    return (f"a{b}" if st == "adult" else st) + f"_{g}{r}"
aud["lib"] = aud.track.map(akey)
T = L[["lib", "tot_aut"]].merge(aud[["lib", "aut_frag_q15", "diffbind_libsize"]], on="lib")
T["fc_minus_auditor"] = T.tot_aut - T.aut_frag_q15
print(T.to_string()); T.to_csv(RES / "fc_totals_vs_auditor.tsv", sep="\t", index=False)
