# research/reviews/opus_audit/align_filters/code/compare_labels.py
"""Adult H2AK119ub full-peak run: compare emulated calls (realigned public fragments, all settings)
with the lab's up/down/invariant full-peak BED labels (whose BAMs are absent on EC2).
Usage: python compare_labels.py PREFIX LABELS_TSV OUT_TSV"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
prefix, labels, out = sys.argv[1:4]
lab = pd.read_csv(labels, sep="\t")
lab_call = lab.call.map({"up": 1, "down": -1, "invariant": 0}).to_numpy()
auto = lab.chrom.str.match(r"^chr\d+$").to_numpy()
rows = []
ref = None
for s in ["Q0", "Q10", "Q15", "Q30", "Q0D", "Q15D", "Q30D"]:
    d = pd.read_csv(f"{prefix}_deseq_{s}.tsv.gz", sep="\t").set_index("site").reindex(lab.site)
    call = np.where(d.padj.to_numpy() < 0.05, np.sign(d.log2FC.to_numpy()), 0)
    if s == "Q15":
        ref = call
    rows.append({"setting": s, "n_calls_autosomal": int((call[auto] != 0).sum()), "n_up": int((call[auto] > 0).sum()),
                 "n_down": int((call[auto] < 0).sum()),
                 "lab_up_autosomal": int((lab_call[auto] > 0).sum()), "lab_down_autosomal": int((lab_call[auto] < 0).sum()),
                 "agree_up": int(((call > 0) & (lab_call > 0) & auto).sum()), "agree_down": int(((call < 0) & (lab_call < 0) & auto).sum()),
                 "jaccard_vs_lab": ((call != 0) & (lab_call != 0) & auto).sum() / (((call != 0) | (lab_call != 0)) & auto).sum(),
                 "sign_disagree_vs_lab": int(((call != 0) & (lab_call != 0) & (call != lab_call) & auto).sum())})
t = pd.DataFrame(rows)
q = {r.setting: r for r in t.itertuples()}
for s in t.setting:
    d = pd.read_csv(f"{prefix}_deseq_{s}.tsv.gz", sep="\t").set_index("site").reindex(lab.site)
    call = np.where(d.padj.to_numpy() < 0.05, np.sign(d.log2FC.to_numpy()), 0)
    t.loc[t.setting == s, "jaccard_vs_Q15"] = ((call != 0) & (ref != 0) & auto).sum() / (((call != 0) | (ref != 0)) & auto).sum()
t.round(4).to_csv(out, sep="\t", index=False)
print(f"chrX/other sites not countable from autosomal-only parquets: {int((~auto).sum())}")
print(t.round(3).to_string())
