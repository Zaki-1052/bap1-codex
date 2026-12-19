# research/reviews/opus_audit/snp_blocks/verify/code/atac_structure.py
"""Structure of the 384 selected ATAC contrasts and symmetric leave-one-out positions of every ATAC library
(selection |delta| > 2*SD_ctrl/sqrt(n_ctrl) recomputed without the library being placed).
Usage: python atac_structure.py  (run from the verify folder, after quick_checks.py)"""
import pandas as pd, numpy as np
S = pd.read_csv("results/atac_sensitivity_recomputed.tsv.gz", sep="\t")
sel = S[S.d5.abs() > 2 * S.sdc / np.sqrt(6)]
print("selected", len(sel), "distinct numerator/denominator pairs", sel.groupby(["numerator", "denominator"]).ngroups,
      "of", S.groupby(["numerator", "denominator"]).ngroups, "; methods", sel.method.nunique(), "; metrics", sel.metric.nunique())
pp = sel.groupby(["numerator", "denominator"]).agg(pos_mut1_median=("pos_mut1", "median"), chg_median=("chg_drop_ATACmut1", "median"))
print("per pair medians: ATACmut1 position median-of-pair-medians", round(pp.pos_mut1_median.median(), 3),
      "IQR", round(pp.pos_mut1_median.quantile(.25), 3), round(pp.pos_mut1_median.quantile(.75), 3),
      "; change% median-of-pair-medians", round(pp.chg_median.median(), 2))
X = pd.read_csv("/data2/codex/research/investigations/fragments/results/ATAC_ratios.tsv.gz", sep="\t")
rows = []
for k, g in X.groupby(["numerator", "denominator", "method", "metric"]):
    v = g.set_index("sample").value
    c = v[v.index.str.startswith("ATACctrl")]; m = v[v.index.str.startswith("ATACmut")]
    if len(c) != 6 or len(m) != 6: continue
    for s in list(c.index) + list(m.index):
        cc = c.drop(s, errors="ignore"); mm = m.drop(s, errors="ignore")
        d = mm.mean() - cc.mean(); sd = cc.std(ddof=1)
        if abs(d) > 2 * sd / np.sqrt(len(cc)):
            rows.append(dict(lib=s, pos=(v[s] - cc.mean()) / d))
R = pd.DataFrame(rows).groupby("lib").pos.agg(["size", "median", lambda x: x.quantile(.25), lambda x: x.quantile(.75)])
R.columns = ["n_selected", "median_position", "q25", "q75"]
print(R.round(3).to_string())
R.to_csv("results/atac_loo_positions.tsv", sep="\t", float_format="%.4g")
