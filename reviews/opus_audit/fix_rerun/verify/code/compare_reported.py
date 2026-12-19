# research/reviews/opus_audit/fix_rerun/verify/code/compare_reported.py
"""Compare the independent recomputations (scratch outputs of check3_temporal.py and check3_classes.py) with the
rerun's reported tables, as committed in f3e434e (extracted to SCRATCH/reported_f3e434e/ with git show). Tolerance fixed before computing: |diff| <= 0.002 (log2 units). Also checks exact identity
of my peak counts / readable totals with the rerun's peak_counts.tsv.gz / libraries.tsv (read only AFTER my
counts were written), and that panel D equals the mean of level_strata's held-out H3K27ac rows.
Usage: python compare_reported.py SCRATCH OUT.tsv
"""
import sys

import numpy as np
import pandas as pd

S = sys.argv[1]
X = S + "/reported_f3e434e/"  # rerun-version tables extracted with git show f3e434e:<path>
T = X + "investigations/temporal_order/results/"
U = X + "investigations/ub_composition/"
FR = X + "reviews/opus_audit/fix_rerun/results/"
TOL = 0.002
rows = []


def add(q, mine, rep, src, tol=TOL):
    rows.append({"quantity": q, "mine": mine, "reported": rep, "diff": mine - rep, "ok": abs(mine - rep) <= tol, "source": src})


# --- temporal summary
mine = pd.read_csv(S + "/temporal/my_heldout_summary.tsv", sep="\t", header=[0, 1], index_col=0)
rep = pd.read_csv(T + "heldout_summary.tsv", sep="\t", header=[0, 1], index_col=0)
gmap = {"canonical": "canonical_ubUp_acDown", "neither": "neither", "ubUp_acFlat": "ubUp_acFlat", "acDown_ubFlat": "acDown_ubFlat"}
cmap = {"adult_ub_heldout": "adult_ub_heldout", "adult_ac_heldout": "adult_ac_heldout", "p12_ub": "p12_ub", "p12_ac": "p12_ac",
        "dev_ub_heldout": "ctrl_dev_ub", "dev_ac_heldout": "ctrl_dev_ac", "n": "n"}
for g, rg in gmap.items():
    for c, rc in cmap.items():
        for st in ["mean", "min", "max"]:
            add(f"temporal {g} {c} {st}", float(mine.loc[g, (c, st)]), float(rep.loc[rg, (rc, st)]), "temporal_order/results/heldout_summary.tsv",
                tol=0.0 if c == "n" else TOL)
# all-controls dev values quoted in the rerun report (fragments-only step)
for g, c, v in [("canonical", "dev_ub_allctrl", 0.449), ("neither", "dev_ub_allctrl", 0.161),
                ("canonical", "dev_ac_allctrl", 1.449), ("neither", "dev_ac_allctrl", 0.839)]:
    add(f"temporal {g} {c} mean (quoted, 3 dp)", float(mine.loc[g, (c, "mean")]), v, "fix_rerun README", tol=0.0006)
# --- level strata (new held-out) vs reported level_strata.tsv and panel D; old vs superseded level_strata
LS = pd.read_csv(S + "/temporal/my_level_strata.tsv", sep="\t", header=[0, 1], index_col=0)
rl = pd.read_csv(T + "level_strata.tsv", sep="\t")
rn = rl[rl.stratifier == "ctrl_ac_level_onedate"].groupby("q")[["ub_eff_heldout", "ac_eff"]].mean()
pdD = pd.read_csv(U + "results/figure_panelD.tsv", sep="\t", index_col=0)
for q in range(10):
    add(f"level_strata new ub q{q}", LS.loc[q, ("new_heldout", "ub")], rn.loc[q, "ub_eff_heldout"], "level_strata.tsv")
    add(f"level_strata new ac q{q}", LS.loc[q, ("new_heldout", "ac")], rn.loc[q, "ac_eff"], "level_strata.tsv")
    add(f"panelD ub q{q}", LS.loc[q, ("new_heldout", "ub")], pdD.loc[q, "ub"], "figure_panelD.tsv")
    add(f"panelD ac q{q}", LS.loc[q, ("new_heldout", "ac")], pdD.loc[q, "ac"], "figure_panelD.tsv")
    add(f"level_strata(rerun) == panelD ub q{q} (construction)", rn.loc[q, "ub_eff_heldout"], pdD.loc[q, "ub"], "consistency", tol=1e-12)
    add(f"level_strata(rerun) == panelD ac q{q} (construction)", rn.loc[q, "ac_eff"], pdD.loc[q, "ac"], "consistency", tol=1e-12)
ro = pd.read_csv(T + "superseded/level_strata.tsv.halfpair", sep="\t")
ro = ro[ro.stratifier == "ctrl_ac_level"].groupby("q")[["ub_eff_heldout", "ac_eff"]].mean()
for q in range(10):
    add(f"level_strata OLD ub q{q}", LS.loc[q, ("old_allctrl", "ub")], ro.loc[q, "ub_eff_heldout"], "superseded/level_strata.tsv.halfpair")
    add(f"level_strata OLD ac q{q}", LS.loc[q, ("old_allctrl", "ac")], ro.loc[q, "ac_eff"], "superseded/level_strata.tsv.halfpair")
# --- matched contrasts
mm = pd.read_csv(S + "/classes/my_matched_summary.tsv", sep="\t")
mc = pd.read_csv(U + "compartment/matched_contrasts.tsv", sep="\t")
am = {"ring1b": ("ring1b", "adult"), "me3_P12": ("me3", "P12"), "ub_adult": ("ub", "adult")}
for r in mm[mm.units == "all"].itertuples():
    mk, ag = am[r.assay]
    x = mc[(mc.focal == r.focal) & (mc.pc == r.pc) & (mc.mark == mk) & (mc.age == ag)].iloc[0]
    add(f"matched {r.focal} {r.pc} {r.assay} mean", r.mean, x["mean"], "compartment/matched_contrasts.tsv")
    add(f"matched {r.focal} {r.pc} {r.assay} n_neg", r.n_neg, x["n_neg"], "compartment/matched_contrasts.tsv", tol=0)
r8 = pd.read_csv(FR + "ring1b_matched_all4_vs_260810.tsv", sep="\t")
r8 = r8[(r8.version != "halfpair") & (r8.pairs == "260810_only")]
for r in mm[mm.units == "260810"].itertuples():
    x = r8[(r8.focal == r.focal) & (r8.pc == r.pc)]
    if len(x):
        add(f"matched {r.focal} {r.pc} ring1b 260810-only mean", r.mean, x["mean"].iloc[0], "fix_rerun ring1b_matched_all4_vs_260810.tsv")
        add(f"matched {r.focal} {r.pc} ring1b 260810-only n_neg", r.n_neg, x["n_neg"].iloc[0], "fix_rerun ring1b_matched_all4_vs_260810.tsv", tol=0)
# --- Hox scaled RING1B (new opus parquets) vs hox_snr_check.tsv (polycomb-parquet route)
hx = pd.read_csv(S + "/classes/my_hox_scaled_ring1b.tsv", sep="\t").set_index("unit")
hs = pd.read_csv(U + "results/hox_snr_check.tsv", sep="\t")
hs = hs[hs.assay == "RING1B_adult"].set_index("pair")
for u in hx.index:
    add(f"hox adj RING1B {u}", hx.loc[u, "adj_hox"], hs.loc[u, "adj_hox"], "ub_composition/results/hox_snr_check.tsv")
    add(f"hox raw log2 RING1B {u}", hx.loc[u, "raw_log2_hox"], hs.loc[u, "log2_share_ratio"], "hox_snr_check.tsv", tol=1e-4)
add("hox adj RING1B mean all4", hx.adj_hox.mean(), hs.adj_hox.mean(), "hox_snr_check.tsv")
add("hox adj RING1B mean 260810", hx[hx.index.str.startswith("260810")].adj_hox.mean(), hs[hs.index.str.startswith("260810")].adj_hox.mean(), "hox_snr_check.tsv")
# polycomb figure panel C (RING1B raw Hox and quiet)
fp = pd.read_csv(U + "results/figure_polycomb_data.tsv", sep="\t")
fp = fp[fp.panel.str.startswith("C ")].set_index("class")
assert fp.index.is_unique
sh = pd.read_csv(S + "/classes/my_library_shares.tsv", sep="\t")
sh = sh[sh.assay == "ring1b"]
q = [np.log2(g[g.geno == "mut"].s_quiet.iloc[0] / g[g.geno == "ctrl"].s_quiet.iloc[0]) for _, g in sh.groupby("unit")]
add("figure_polycomb C RING1B quiet raw mean", float(np.mean(q)), fp.loc["Quiet chromatin", "mean"], "figure_polycomb_data.tsv")
add("figure_polycomb C RING1B Hox raw mean", hx.raw_log2_hox.mean(), fp.loc["Hox clusters", "mean"], "figure_polycomb_data.tsv")
D = pd.DataFrame(rows)
# --- exact identity of counts (read only now)
mc_ = pd.read_csv(S + "/temporal/my_peak_counts.tsv.gz", sep="\t", index_col=0)
rc_ = pd.read_csv(T + "peak_counts.tsv.gz", sep="\t", index_col=0)
lib = pd.read_csv(T + "libraries.tsv", sep="\t").set_index("name").readable_total
myr = pd.read_csv(S + "/temporal/my_readable.tsv", sep="\t", index_col=0).readable_total
same_counts = list(mc_.index) == list(rc_.index) and (mc_[rc_.columns] == rc_).all().all()
same_read = (myr.loc[lib.index] == lib).all()
D.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.6f")
pd.set_option("display.width", 220)
D["ok"] = D.ok.astype(bool)
print(D[~D.ok].to_string(index=False) if (~D.ok).any() else "no comparison outside tolerance")
print("comparisons", len(D), "ok", int(D.ok.sum()), "max |diff| (non-count)", D[~D.quantity.str.contains(" n |n_neg| n ")]["diff"].abs().max())
print("peak counts identical (38 libs x", len(rc_), "peaks):", bool(same_counts), "| readable totals identical:", bool(same_read))
key = ["temporal canonical p12_ub mean", "temporal canonical p12_ac mean", "temporal canonical dev_ub_heldout mean",
       "temporal neither dev_ub_heldout mean", "temporal canonical dev_ac_heldout mean", "temporal neither dev_ac_heldout mean",
       "matched me3_only all ring1b mean", "matched me3_only all ring1b 260810-only mean", "hox adj RING1B mean all4", "hox adj RING1B mean 260810"]
print(D[D.quantity.isin(key)][["quantity", "mine", "reported", "diff"]].to_string(index=False))
