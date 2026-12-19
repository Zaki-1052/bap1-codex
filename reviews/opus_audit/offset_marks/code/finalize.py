# research/reviews/opus_audit/offset_marks/code/finalize.py
"""Assemble the deliverables p99.tsv, offsets.tsv and results/summary_by_set.tsv.

Inputs (all from summarize.py runs): results/p99_own.tsv + offsets_own.tsv (each set's own membership),
results/p99_joint.tsv + offsets_joint.tsv (alternative run memberships: adult GST 16-track run, CTCF pairs,
P12+adult GST 260404), results/p99_proxy.tsv + offsets_proxy.tsv (single-file sdsc/ref_bigwigs proxies),
results/signatures.tsv (2-decimal grid / RPKM integer-multiple signatures, chr19).

rule_status (per set and membership):
  * identical_p99 = all plotted p99 equal at 2 decimals (exact; every genuine run agrees exactly);
  * 'applied' when identical_p99 and the tracks are on the 0.01 grid;
  * own-membership adult GST and CTCF sets point to the joint run where identity holds;
  * 'not applied' for tracks with RPKM-like values (ATAC, P12 H3K4me3 references);
  * single-file proxies on the 0.01 grid with unequal p99: rnorm outputs of an unidentified run (a 2-track
    subset of a real run need not share p99; e.g. adult H2AK119ub Ctrl4/Mut2: 9.04 vs 8.82);
  * K36me3 and MeCP2 sdsc proxies: averages of 6 and 8 two-decimal tracks (code/average_grid.py).
adult_ub base layer: the last run's inputs, 8 of 12 already rnorm outputs (lab_trace; signatures.tsv), so
its 'base' offset is not an RPKM residual and its percentile_term covers the last run only (relabelled).
"""
import numpy as np, pandas as pd

sig = pd.read_csv("results/signatures.tsv", sep="\t")
sig_kind = {r.path: ("2dp_grid" if r.frac_on_0p01_grid > 0.99 else
                     "rpkm_integer" if r.frac_integer_multiple_of_vmin > 0.98 else "neither") for r in sig.itertuples()}
parts_p, parts_o = [], []
for mem, fp, fo in (("own", "results/p99_own.tsv", "results/offsets_own.tsv"),
                    ("joint", "results/p99_joint.tsv", "results/offsets_joint.tsv"),
                    ("proxy", "results/p99_proxy.tsv", "results/offsets_proxy.tsv")):
    p = pd.read_csv(fp, sep="\t"); p.insert(1, "membership", mem); parts_p.append(p)
    o = pd.read_csv(fo, sep="\t"); o.insert(1, "membership", mem); parts_o.append(o)
P = pd.concat(parts_p, ignore_index=True); O = pd.concat(parts_o, ignore_index=True)
P["signature_chr19"] = P.path.map(sig_kind).fillna("not_checked")

JOINT_OF = {"adult_gst_250724": "gst_adult_all16", "adult_gst_250917": "gst_adult_all16",
            "adult_gst_260404": "gst_adult_all16", "adult_ctcf": "ctcf_NEB + ctcf_PCI (one run per preparation pair)"}
NOTES = {"adult_atac": "not applied: RPKM-like values (integer multiples), p99 unequal",
         "P12_k4": "not applied: RPKM-like values; two control reference tracks only",
         "gst_260404_all6": "alternative membership tested and rejected (P12 7.44 vs adult 9.58)",
         "proxy_k36me3": "mean of the 6 rnorm replicates per genotype (0.01/6 grid; totals equal to 1e-6, code/proxy_totals.py)",
         "proxy_mecp2": "mean of the 8 ctrl / 8 mut adult GST tracks of the 16-track run, incl. the 260404 pair (0.01/8 grid; totals equal to 1e-6, code/proxy_totals.py)",
         "proxy_ub": "byte-identical to adult H2AK119ub Ctrl4 (2024-07-25) and Mut2 (2024-01-03) of the 12-track run; cross-date pair",
         "proxy_ac": "ctrl byte-identical to adult H3K27ac Ctrl1; mut = Mut1 x 0.9724 (another 2-dp run); both 2024-01-03",
         "proxy_z": "H2A.Z late ctrl_1 x 1.2474 and mut_1 x 1.2137 (2-dp grid; another run)",
         "proxy_atac": "ATACctrl2 x 0.5986 and ATACmut2 x 0.6209 (2-dp grid: a percentile run the plotted ATAC tracks did not get)",
         "proxy_me3": "mut = plotted H3K27me3mut2 x 0.9832; ctrl matches no plotted replicate (r <= 0.82)",
         "proxy_k27me1": "the manifest adult_k27me1 pair (same files); 2-dp grid, run unidentified",
         "proxy_k4": "the manifest adult_k4 pair (same files); ctrl = /media/rs_256/pearson_corr/H3K4me3230927ctrlRnormTogether.bw"}
status = {}
for (sid, mem), s in P[P.layer == "plotted"].groupby(["set_id", "membership"]):
    ident = s.p99_lab_rule.round(2).nunique() == 1
    grid = (s.signature_chr19 == "2dp_grid").all()
    if sid in NOTES:
        st = NOTES[sid]
    elif sid in JOINT_OF:
        st = f"applied in joint run: {JOINT_OF[sid]}" + ("" if ident else " (p99 unequal on this subset)")
    elif ident and grid and len(s) > 1:
        st = "applied: identical p99 within run"
    elif grid and not ident:
        st = "rnorm output (0.01 grid) of an unidentified run; p99 unequal on this pair"
    else:
        st = "indeterminate"
    status[(sid, mem)] = (ident, st)
P["identical_p99_2dp"] = [status.get((r.set_id, r.membership), (np.nan, ""))[0] if r.layer == "plotted" else np.nan for r in P.itertuples()]
P["rule_status"] = [status.get((r.set_id, r.membership), (np.nan, ""))[1] if r.layer == "plotted" else "" for r in P.itertuples()]
P.loc[(P.set_id == "adult_ub") & (P.layer == "base"), "layer"] = "base_chained_input"
P = P.drop(columns=["rule_applied"])
P.to_csv("p99.tsv", sep="\t", index=False)

O.loc[(O.set_id == "adult_ub") & (O.layer == "base"), "layer"] = "base_chained_input"
O["note"] = ""
O.loc[O.set_id == "adult_ub", "note"] = "base = last-run input; 8/12 inputs already rnorm; percentile_term = last run only"
O.loc[(O.n_ctrl == 1) & (O.n_mut == 1), "note"] = (O.loc[(O.n_ctrl == 1) & (O.n_mut == 1), "note"] + "; single pair").str.strip("; ")
O.to_csv("offsets.tsv", sep="\t", index=False)


def get(sid, mem, layer, scheme):
    x = O[(O.set_id == sid) & (O.membership == mem) & (O.layer == layer) & (O.scheme == scheme)]
    return float(x.log2_offset.iloc[0]) if len(x) else np.nan


def per(sid, mem, scheme):
    x = O[(O.set_id == sid) & (O.membership == mem) & (O.layer == "plotted") & (O.scheme == scheme)]
    return "; ".join(f"{b}: {v:+.3f} ({int(c)}v{int(m)})" for b, v, c, m in zip(x.batch, x.log2_offset, x.n_ctrl, x.n_mut))


rows = []
for (sid, mem), s in P[P.layer == "plotted"].groupby(["set_id", "membership"], sort=False):
    base_layer = "base_chained_input" if sid == "adult_ub" else "base"
    rows.append(dict(set_id=sid, membership=mem, n_ctrl=int((s.condition == "ctrl").sum()), n_mut=int((s.condition == "mut").sum()),
                     p99_values=",".join(sorted(set(f"{v:.2f}" for v in s.p99_lab_rule))), rule_status=status[(sid, mem)][1],
                     offset_pooled=get(sid, mem, "plotted", "pooled"), offset_paired_mean=get(sid, mem, "plotted", "paired_mean"),
                     offset_primary_pooled=get(sid, mem, "plotted", "primary_pooled"),
                     offset_run_paired_mean=get(sid, mem, "plotted", "run_paired_mean"),
                     per_batch=per(sid, mem, "batch"), per_run=per(sid, mem, "run_batch"),
                     base_layer=base_layer if (P[(P.set_id == sid) & (P.membership == mem)].layer == base_layer).any() else "",
                     base_offset_pooled=get(sid, mem, base_layer, "pooled"),
                     plotted_minus_base_pooled=get(sid, mem, "plotted", "pooled") - get(sid, mem, base_layer, "pooled")))
T = pd.DataFrame(rows)


def robust(sid, mem):
    """Median-based pooled offset and the range of the pooled offset when one library is left out."""
    s = P[(P.set_id == sid) & (P.membership == mem) & (P.layer == "plotted")]
    c, m = s[s.condition == "ctrl"].T_read.values, s[s.condition == "mut"].T_read.values
    if len(c) == 0 or len(m) == 0:
        return np.nan, np.nan, np.nan
    med = np.log2(np.median(m) / np.median(c))
    loo = []
    for i in range(len(c)):
        if len(c) > 1:
            loo.append(np.log2(m.mean() / np.delete(c, i).mean()))
    for i in range(len(m)):
        if len(m) > 1:
            loo.append(np.log2(np.delete(m, i).mean() / c.mean()))
    return med, (min(loo) if loo else np.nan), (max(loo) if loo else np.nan)


R3 = [robust(r.set_id, r.membership) for r in T.itertuples()]
T["offset_median_based"] = [x[0] for x in R3]
T["pooled_leave_one_out_min"] = [x[1] for x in R3]
T["pooled_leave_one_out_max"] = [x[2] for x in R3]
T.to_csv("results/summary_by_set.tsv", sep="\t", index=False)
pd.set_option("display.width", 320); pd.set_option("display.max_colwidth", 70)
print(T.drop(columns=["per_batch", "per_run"]).round(3).to_string(index=False))
