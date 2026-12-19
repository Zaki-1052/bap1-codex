# research/reviews/opus_audit/code_delegates_2/verify/code/v5_me3_active_pairings.py
"""CD2-2 side check: adult H3K27me3 'active sites gaining H2AK119ub' minus 'active sites without a call'
(log2 mut/ctrl share difference) under both possible pairings of the 2025-04-01 libraries, from integer
cell counts in other_assays/results/class_overlay_counts.tsv (readable_total denominator cancels in the contrast).
"""
import itertools
import numpy as np
import pandas as pd

C = pd.read_csv("/data2/codex/research/investigations/ub_composition/other_assays/results/class_overlay_counts.tsv", sep="\t", dtype={"pair": str})
d = C[C.assay == "H3K27me3_adult"].set_index("sample")
d["L"] = np.log2(d["n_active__up"] / d["n_active__none"])
fixed = [("H3K27me3LateCtrl1", "H3K27me3LateMut1"), ("H3K27me3LateCtrl2", "H3K27me3LateMut2")]
rows = []
for perm in itertools.permutations(["H3K27me3LateMut3", "H3K27me3LateMut4"]):
    pairs = fixed + list(zip(["H3K27me3LateCtrl3", "H3K27me3LateCtrl4"], perm))
    eff = [d.loc[m, "L"] - d.loc[c, "L"] for c, m in pairs]
    rows.append(dict(pairing=";".join(f"{c[-5:]}:{m[-4:]}" for c, m in pairs), effects=",".join(f"{e:+.3f}" for e in eff),
                     n_positive=sum(e > 0 for e in eff), mean=np.mean(eff)))
R = pd.DataFrame(rows)
R.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_2/verify/results/v5_me3_active_pairings.tsv", sep="\t", index=False, float_format="%.4f")
print(R.to_string(index=False))
