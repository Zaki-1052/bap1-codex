# research/reviews/opus_audit/gst_scale/code/heldout.py
"""Scale-free tests of 'increased binding in adult mutants, weaker in young'.

All quantities are ratios of two counts from the same library, so any per-library factor (depth, percentile,
spike-in) cancels. Counts: MAPQ>=30 unique autosomal fragments overlapping the 199,515 autosomal adult windows.
Selection (to avoid circularity): windows called UP or DOWN (padj<0.05) by DESeq2 on the 250917 libraries only
(diffbind_full scale; deseq_b250917__diffbind_full__cond). Measured in every library:
  E_up   = log2(fragments in UP windows / fragments in all windows)
  E_down = log2(fragments in DOWN windows / fragments in all windows)
  E_upbg = log2(fragments in UP windows / fragments outside every window)
  FRiP   = log2(fragments in all windows / all fragments)
Per batch: mean over mutants minus mean over controls, with per-library values. 250917 is in-sample (circular).
Also: aggregate vs typical change in the lab's non-significant windows (share scale), per batch.
Outputs: results/heldout_libraries.tsv, results/heldout_contrasts.tsv, results/ns_aggregate_vs_median.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale")
lib = pd.read_csv(RES / "lib_table.tsv", sep="\t", dtype={"batch": str}).set_index("track")
pk = pd.read_csv(RES / "peak_windows.tsv.gz", sep="\t")
C = pd.read_parquet(SCR / "peak_counts_q30u.parquet").set_index("peak_id")
sel = pd.read_csv(SCR / "deseq_b250917__diffbind_full__cond.tsv.gz", sep="\t").set_index("peak_id")
assert (sel.index.values == C.index.values).all()
up = sel.index[(sel.padj < 0.05) & (sel.log2FC > 0)]
dn = sel.index[(sel.padj < 0.05) & (sel.log2FC < 0)]
print("selection 250917: UP", len(up), "DOWN", len(dn), flush=True)

tot_w = C.sum(axis=0)
rows = []
for t in C.columns:
    r = lib.loc[t]
    bg = r.frag_q30u - tot_w[t]
    rows.append(dict(track=t, stage=r.stage, batch=r.batch, genotype=r.genotype,
                     E_up=np.log2(C.loc[up, t].sum() / tot_w[t]), E_down=np.log2(C.loc[dn, t].sum() / tot_w[t]),
                     E_upbg=np.log2(C.loc[up, t].sum() / bg), FRiP=np.log2(tot_w[t] / r.frag_q30u)))
L = pd.DataFrame(rows)
L.to_csv(RES / "heldout_libraries.tsv", sep="\t", index=False)
out = []
for (stage, batch), s in L.groupby(["stage", "batch"]):
    if set(s.genotype) != {"ctrl", "mut"}:
        continue
    d = dict(stage=stage, batch=batch, n_ctrl=int((s.genotype == "ctrl").sum()), n_mut=int((s.genotype == "mut").sum()),
             in_sample=(batch == "250917" and stage == "adult"))
    for k in ("E_up", "E_down", "E_upbg", "FRiP"):
        c, m = s[s.genotype == "ctrl"][k], s[s.genotype == "mut"][k]
        d[f"{k}_mut_minus_ctrl"] = m.mean() - c.mean()
        d[f"{k}_ctrl_range"] = f"{c.min():.3f}..{c.max():.3f}"
        d[f"{k}_mut_range"] = f"{m.min():.3f}..{m.max():.3f}"
    out.append(d)
O = pd.DataFrame(out)
O.to_csv(RES / "heldout_contrasts.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(L.round(3).to_string())
print(O.round(3).to_string())

# aggregate vs median in the lab's NS windows (share scale)
pk["status"] = np.where(pk.FDR < 0.05, np.where(pk.Fold > 0, "UP", "DOWN"), "NS")
ns = pk.peak_id[pk.status == "NS"].values
S = C.div(lib.frag_q30u.reindex(C.columns), axis=1)
agg = []
for (stage, batch), s in lib.loc[C.columns].groupby(["stage", "batch"]):
    if set(s.genotype) != {"ctrl", "mut"} or stage != "adult":
        continue
    cm = S.loc[ns, s.index[s.genotype == "ctrl"]].mean(axis=1)
    mm = S.loc[ns, s.index[s.genotype == "mut"]].mean(axis=1)
    ok = (cm > 0) & (mm > 0)
    win = np.log2(mm[ok] / cm[ok])
    base = C.loc[ns, s.index].sum(axis=1)[ok]
    q = pd.qcut(base.rank(method="first"), 5, labels=False)
    d = dict(batch=batch, n_windows=int(ok.sum()), aggregate_log2=float(np.log2(mm.sum() / cm.sum())),
             median_window_log2=float(win.median()))
    for k in range(5):
        d[f"aggregate_q{k + 1}_by_count"] = float(np.log2(mm[ok][q == k].sum() / cm[ok][q == k].sum()))
    agg.append(d)
A = pd.DataFrame(agg)
A.to_csv(RES / "ns_aggregate_vs_median.tsv", sep="\t", index=False)
print(A.round(4).to_string())
