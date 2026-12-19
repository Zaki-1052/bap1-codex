# research/reviews/opus_audit/gst_young/code/run_term.py
"""Adult 7 v 7 with and without a sequencing-run term (250724 vs 250917), on the lab's adult regions.

Compares: the lab's archived calls (autosomal), the DiffBind-equivalent DESeq2 condition-only refit
(calibration), and DESeq2 ~ run + genotype; overlap of call sets and sign agreement; correlation of the
per-site log2 fold changes estimated in each run alone (250917 5 v 5, 250724 2 v 2; DESeq2 MLE).
Output: results/run_term.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")
reg = pd.read_csv(RES / "regions_adult.tsv.gz", sep="\t")
d = {k: pd.read_csv(SCR / f"deseq_adult_{k}.tsv.gz", sep="\t").set_index("rid")
     for k in ("adult14", "adult14_run", "a250917_5v5", "a250724_2v2", "adult16_run")}
reg = reg.set_index("rid")
lab_sig = reg.FDR < 0.05
rows = []


def callset(k):
    x = d[k]
    return set(x.index[(x.padj < 0.05)])


lab = set(reg.index[lab_sig])
for k in d:
    s = callset(k)
    x = d[k]
    up = set(x.index[(x.padj < 0.05) & (x.lfc > 0)])
    both = lab & s
    sign_agree = np.mean(np.sign(x.loc[list(both), "lfc"]) == np.sign(reg.loc[list(both), "Fold"])) if both else np.nan
    rows.append(dict(item=f"calls_{k}", n=len(s), up=len(up), down=len(s) - len(up), overlap_with_lab=len(both),
                     frac_of_lab=len(both) / len(lab), sign_agree_with_lab=sign_agree))
rows.append(dict(item="calls_lab_archived_autosomal", n=len(lab), up=int((lab_sig & (reg.Fold > 0)).sum()),
                 down=int((lab_sig & (reg.Fold < 0)).sum())))
a, b = d["a250917_5v5"], d["a250724_2v2"]
common = a.index.intersection(b.index)
for scope, idx in (("all_regions", common), ("lab_sig", common.intersection(list(lab)))):
    x, y = a.loc[idx, "lfc"], b.loc[idx, "lfc"]
    ok = x.notna() & y.notna()
    rows.append(dict(item=f"lfc_250917_vs_250724_{scope}", n=int(ok.sum()), pearson=float(np.corrcoef(x[ok], y[ok])[0, 1]),
                     spearman=float(x[ok].rank().corr(y[ok].rank())), sign_agree=float(np.mean(np.sign(x[ok]) == np.sign(y[ok])))))
# calls in each run alone that replicate in the other run's direction and significance
for k1, k2 in (("a250917_5v5", "a250724_2v2"), ("a250724_2v2", "a250917_5v5")):
    s1 = d[k1][d[k1].padj < 0.05]
    o = d[k2].reindex(s1.index)
    rows.append(dict(item=f"{k1}_calls_in_{k2}", n=len(s1), same_sign=float(np.mean(np.sign(o.lfc) == np.sign(s1.lfc))),
                     also_sig_same_sign=int(((o.padj < 0.05) & (np.sign(o.lfc) == np.sign(s1.lfc))).sum())))
R = pd.DataFrame(rows)
R.to_csv(RES / "run_term.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(R.to_string())
