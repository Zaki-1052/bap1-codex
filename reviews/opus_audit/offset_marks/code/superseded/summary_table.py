# research/reviews/opus_audit/offset_marks/code/summary_table.py
"""One row per audited set: rule status, p99, offsets (plotted layer), RPKM residual and percentile term.
Membership for adult GST (one 16-track run) and CTCF (one run per preparation pair) comes from the joint
tests (results/p99_joint.tsv); every other set uses its own membership (p99.tsv)."""
import numpy as np, pandas as pd
P = pd.read_csv("p99.tsv", sep="\t"); O = pd.read_csv("offsets.tsv", sep="\t")
PJ = pd.read_csv("results/p99_joint.tsv", sep="\t"); OJ = pd.read_csv("results/offsets_joint.tsv", sep="\t")
PP = pd.read_csv("results/p99_proxy.tsv", sep="\t"); OP = pd.read_csv("results/offsets_proxy.tsv", sep="\t")
rows = []
def get(Ox, sid, layer, scheme):
    x = Ox[(Ox.set_id == sid) & (Ox.layer == layer) & (Ox.scheme == scheme)]
    return float(x.log2_offset.iloc[0]) if len(x) else np.nan
def batches(Ox, sid, scheme="batch"):
    x = Ox[(Ox.set_id == sid) & (Ox.layer == "plotted") & (Ox.scheme == scheme)]
    return "; ".join(f"{b}: {v:+.3f} ({int(c)}v{int(m)})" for b, v, c, m in zip(x.batch, x.log2_offset, x.n_ctrl, x.n_mut))
for src, Px, Ox in (("own", P, O), ("joint", PJ, OJ), ("proxy", PP, OP)):
    for sid, s in Px[Px.layer == "plotted"].groupby("set_id"):
        sc = "run_" if (Ox[(Ox.set_id == sid)].scheme == "run_paired_mean").any() else ""
        rows.append(dict(set_id=sid, membership=src, n_ctrl=int((s.condition == "ctrl").sum()), n_mut=int((s.condition == "mut").sum()),
                         p99_min=s.p99_lab_rule.min(), p99_max=s.p99_lab_rule.max(), rel_spread=s.p99_lab_rule.max() / s.p99_lab_rule.min() - 1,
                         identical_p99=bool(s.p99_lab_rule.max() / s.p99_lab_rule.min() - 1 < 0.01),
                         offset_pooled=get(Ox, sid, "plotted", "pooled"), offset_paired_mean=get(Ox, sid, "plotted", "paired_mean"),
                         offset_primary_pooled=get(Ox, sid, "plotted", "primary_pooled"), offset_run_paired_mean=get(Ox, sid, "plotted", "run_paired_mean"),
                         per_batch=batches(Ox, sid), per_run=batches(Ox, sid, "run_batch"),
                         rpkm_residual_pooled=get(Ox, sid, "base", "pooled"),
                         percentile_term_pooled=(get(Ox, sid, "plotted", "pooled") - get(Ox, sid, "base", "pooled"))))
T = pd.DataFrame(rows)
T.to_csv("results/summary_by_set.tsv", sep="\t", index=False)
pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 120)
print(T.drop(columns=["per_batch", "per_run"]).round(3).to_string(index=False))
