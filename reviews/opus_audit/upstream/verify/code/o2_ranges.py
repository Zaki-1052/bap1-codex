# research/reviews/opus_audit/upstream/verify/code/o2_ranges.py
"""Split ranges (min-max over the 36 selection splits) of the O2 quantities, half vs full P12 files,
for comparison with the ranges quoted in OPUS_REPORT.md (P12 canonical ub 0.42-0.48, ac -0.38 to -0.45)."""
import pandas as pd
out = []
for kind in ["half", "full"]:
    R = pd.read_csv(f"results/o2/o2_splits_{kind}.tsv", sep="\t")
    g = R.groupby("group")[["n", "p12_ub", "p12_ac", "ctrl_dev_ub", "ctrl_dev_ac"]].agg(["min", "max"])
    g.columns = [f"{a}_{b}" for a, b in g.columns]
    g.insert(0, "kind", kind)
    out.append(g)
T = pd.concat(out).reset_index()
T.to_csv("results/o2/o2_split_ranges.tsv", sep="\t", index=False)
print(T.round(4).to_string(index=False))
h = pd.read_csv("results/o2/o2_summary_half.tsv", sep="\t", index_col=0)
f = pd.read_csv("results/o2/o2_summary_full.tsv", sep="\t", index_col=0)
for k, S in [("half", h), ("full", f)]:
    c = S.loc["canonical_ubUp_acDown"]
    print(k, "canonical P12/adult held-out: ub %.4f ac %.4f" % (c.p12_ub / c.adult_ub_heldout, c.p12_ac / c.adult_ac_heldout),
          "| ctrl_dev_ub canonical - neither %.4f" % (S.loc["canonical_ubUp_acDown", "ctrl_dev_ub"] - S.loc["neither", "ctrl_dev_ub"]),
          "| ctrl_dev_ac canonical - neither %.4f" % (S.loc["canonical_ubUp_acDown", "ctrl_dev_ac"] - S.loc["neither", "ctrl_dev_ac"]))
