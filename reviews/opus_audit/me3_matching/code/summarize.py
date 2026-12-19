# research/reviews/opus_audit/me3_matching/code/summarize.py
"""Collect the per-pair excess under each specification into results/summary.tsv."""
from pathlib import Path
import pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
rows = []
R = pd.read_csv(RES / "matched_excess.tsv", sep="\t")
for (c, m), sub in R.groupby(["contrast", "method"]):
    sub = sub.set_index("pair")
    rows.append(dict(spec=f"{c} raw", **{f"pair{p}": sub.excess_raw[p] for p in sub.index}))
    rows.append(dict(spec=f"{c} {m}", **{f"pair{p}": sub.excess_adj[p] for p in sub.index},
                     note=f"ESS comparator {sub.ess_comp.mean():.0f}; treated territory kept {sub.treated_territory_kept.mean():.2f}; "
                          f"jackknife SE {sub.se_adj_jk.min():.3f}-{sub.se_adj_jk.max():.3f}"))
G = pd.read_csv(RES / "glm_coefficients.tsv", sep="\t")
for (mod, term), sub in G[G.term.isin(["ov_up", "ub_change", "ac_change"])].groupby(["model", "term"]):
    sub = sub.set_index("pair")
    rows.append(dict(spec=f"GLM {mod} {term} (log2 per unit)", **{f"pair{p}": sub.coef_log2_per_unit[p] for p in sub.index}))
    rows.append(dict(spec=f"GLM {mod} {term} (log2 per SD)", **{f"pair{p}": sub.coef_log2_per_sd[p] for p in sub.index}))
D = pd.read_csv(RES / "decomposition.tsv", sep="\t")
for (cg, spec), sub in D.groupby(["comparator", "spec"]):
    sub = sub.set_index("pair")
    rows.append(dict(spec=f"ebal active:up-vs-{cg} {spec}", **{f"pair{p}": sub.excess[p] for p in sub.index},
                     note=f"comparator ub change {sub.ub_change_comp.mean():.2f} (treated {sub.ub_change_treated.mean():.2f}); ESS {sub.ess_comp.mean():.0f}"))
Mi = pd.read_csv(RES / "mirror_ac_change.tsv", sep="\t").set_index(["overlay", "ac_bin", "pair"]).me3_effect
for a, b, lab in [(("up", "-0.2<ac<=0.2"), ("invariant", "-0.2<ac<=0.2"), "stable ac: up minus invariant"),
                  (("up", "-0.2<ac<=0.2"), ("none", "-0.2<ac<=0.2"), "stable ac: up minus none"),
                  (("invariant", "ac<=-0.5"), ("invariant", "-0.2<ac<=0.2"), "invariant: ac loss minus stable ac"),
                  (("none", "ac<=-0.5"), ("none", "-0.2<ac<=0.2"), "none: ac loss minus stable ac")]:
    rows.append(dict(spec=lab, **{f"pair{p}": Mi[a + (p,)] - Mi[b + (p,)] for p in range(1, 5)}))
O = pd.read_csv(RES / "ubup_by_class.tsv", sep="\t").set_index(["cls", "overlay", "pair"]).me3_effect
for cls in ["quiet_inter", "quiet_genic", "ub_other", "flank", "active"]:
    rows.append(dict(spec=f"{cls}: up minus none", **{f"pair{p}": O[(cls, "up", p)] - O[(cls, "none", p)] for p in range(1, 5)}))
T = pd.DataFrame(rows)
pc = [f"pair{p}" for p in range(1, 5)]
T["mean"] = T[pc].mean(axis=1)
T["n_positive"] = (T[pc] > 0).sum(axis=1)
T.to_csv(RES / "summary.tsv", sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 250, "display.max_colwidth", 90, "display.max_rows", 300)
print(T.round(3).to_string())
