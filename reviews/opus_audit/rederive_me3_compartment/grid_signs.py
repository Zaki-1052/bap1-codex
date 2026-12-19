# research/reviews/opus_audit/rederive_me3_compartment/grid_signs.py
"""Sign counts and value ranges of the matched contrasts across the 24-specification grid."""
import time
import pandas as pd
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
r = pd.read_csv("results/b_matched_contrasts_all_specs.tsv", sep="\t")
m = r.groupby(["assay", "qmode", "dmode", "split", "weights", "estimator", "side"]).value.agg(
    mean="mean", n_neg=lambda v: int((v < 0).sum()), n="size").reset_index()
print(m.groupby(["assay", "side"]).agg(mean_min=("mean", "min"), mean_max=("mean", "max"),
                                       n_neg_min=("n_neg", "min"), n_neg_max=("n_neg", "max"), n_specs=("mean", "size")).round(4).to_string())
p = r[(r.qmode == "bins50") & (r.dmode == "primary") & (r.split == "quintile") & (r.weights == "territory") & (r.estimator == "wmean")]
print("primary spec: domain bins used vs in side (difference = strata without quiet territory; thin-cell rule dropped none)")
print(p.groupby(["assay", "side"])[["domain_bins_used", "domain_bins_in_side", "n_strata"]].first().to_string())
d = pd.read_csv("results/full_vs_half_identity.tsv", sep="\t")
print("half/full row ratio range:", round((d.n_half / d.n_full).min(), 4), round((d.n_half / d.n_full).max(), 4))
