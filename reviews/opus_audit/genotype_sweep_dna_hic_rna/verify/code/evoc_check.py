# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/evoc_check.py
"""Verifier: evoC retention from the tabix recount, plus robustness of adult mut-F-B2.

Retention = (core/flank of library) / (pooled core/flank of the labelled controls of the same
stage, leaving the library out if it is a control) -- the auditor's definition, recomputed.
Robustness for mut-F-B2 (G3): (a) leave-one-core-CpG-out range; (b) a per-CpG estimator that
does not pool across CpGs: for each core CpG, the library's depth relative to the pooled
controls at that CpG, normalised by the same ratio over flank CpGs; median over core CpGs.
"""
import sys
import numpy as np
import pandas as pd

rows = pd.read_csv(sys.argv[1], sep="\t")
rows["label"] = np.where(rows.library.str.contains("-ctrl-"), "control", "mutant")
out = []
for stage, g in rows.groupby("stage"):
    agg = g.groupby(["library", "label", "window"]).num_total.sum().unstack("window").reset_index()
    for r in agg.itertuples():
        ref = agg[(agg.label == "control") & (agg.library != r.library)]
        ret = (r.core / r.flank) / (ref.core.sum() / ref.flank.sum())
        out.append(dict(stage=stage, library=r.library, label=r.label, core=r.core, flank=r.flank,
                        ref_core=ref.core.sum(), ref_flank=ref.flank.sum(), retention=ret))
res = pd.DataFrame(out)
print(res.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
for stage, g in res.groupby("stage"):
    m = g[g.label == "mutant"]
    c_all = rows[(rows.stage == stage) & (rows.label == "control")].groupby("window").num_total.sum()
    pooled = (m.core.sum() / m.flank.sum()) / (c_all["core"] / c_all["flank"])
    print(f"{stage}: pooled labelled-mutant retention {pooled:.4f}; control range "
          f"{g[g.label=='control'].retention.min():.3f}-{g[g.label=='control'].retention.max():.3f}; "
          f"mutant range {m.retention.min():.3f}-{m.retention.max():.3f}")

# --- G3 robustness for adult mut-F-B2
a = rows[rows.stage == "adult"]
lib = "evoC-Bap1-mut-F-B2"
ctl = a[a.label == "control"].groupby(["window", "pos"]).num_total.sum().rename("ctl")
L = a[a.library == lib].set_index(["window", "pos"]).num_total.rename("lib")
d = pd.concat([ctl, L], axis=1).fillna(0)
core = d.loc["core"]
flank = d.loc["flank"]
F = flank.lib.sum() / flank.ctl.sum()
print(f"\n{lib}: core CpGs with control coverage {len(core)}, with library coverage {(core.lib>0).sum()}")
print("core per-CpG library depth / control depth (sorted):")
pc = (core.lib / core.ctl / F).sort_values()
print(pc.round(3).to_string())
print(f"median per-CpG relative depth (core) = {pc.median():.3f}; mean = {pc.mean():.3f}")
loo = []
for p in core.index:
    c2 = core.drop(p)
    loo.append((c2.lib.sum() / flank.lib.sum()) / (c2.ctl.sum() / flank.ctl.sum()))
print(f"leave-one-core-CpG-out retention range {min(loo):.4f}-{max(loo):.4f} (full {(core.lib.sum()/flank.lib.sum())/(core.ctl.sum()/flank.ctl.sum()):.4f})")
# same per-CpG median for the other adult mutant pools, for comparison
for other in sorted(a[a.label == "mutant"].library.unique()):
    Lo = a[a.library == other].set_index(["window", "pos"]).num_total.rename("lib")
    do = pd.concat([ctl, Lo], axis=1).fillna(0)
    Fo = do.loc["flank"].lib.sum() / do.loc["flank"].ctl.sum()
    po = do.loc["core"].lib / do.loc["core"].ctl / Fo
    print(f"  {other}: per-CpG median {po.median():.3f}, pooled {(do.loc['core'].lib.sum()/do.loc['core'].ctl.sum())/Fo:.3f}")
res.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.5g")
