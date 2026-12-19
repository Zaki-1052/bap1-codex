# research/reviews/opus_audit/fix_rerun/code/compare_outputs.py
"""Compare every rerun output with its superseded half-pair version and write number_changes.tsv.

Old = <folder>/superseded/<file>.halfpair (copied before the rerun); new = the rerun file in place.
Writes detailed comparison tables to OUTDIR/results/ and OUTDIR/number_changes.tsv (quoted quantities from
OPUS_REPORT.md, investigations/ub_composition/README.md and memory/hypotheses.md, old vs new).
Regression guards (adult-only quantities that must not change) raise SystemExit when violated.
Usage: python compare_outputs.py OUTDIR AUDIT_PREFIX
  AUDIT_PREFIX = prefix of code_main/code/temporal_audit.py run on the new temporal results
                 (gives ctrl_dev with all adult controls on the full-pair counts: the 'fragments only' stage).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

OUTDIR = Path(sys.argv[1]); AUDIT = sys.argv[2]
RES = OUTDIR / "results"
T = "/data2/codex/research/investigations/temporal_order/results/"
TO = T + "superseded/"
U = "/data2/codex/research/investigations/ub_composition/"
CM = U + "compartment/"
CMO = CM + "superseded/"
UR = U + "results/"
URO = UR + "superseded/"
guard_fail = []


def old(path_new, folder_old):
    return folder_old + Path(path_new).name + ".halfpair"


def guard(name, ok, detail=""):
    print(("GUARD OK   " if ok else "GUARD FAIL ") + name, detail, flush=True)
    if not ok:
        guard_fail.append(name)


# ---------------- temporal_order ----------------
Ln = pd.read_csv(T + "libraries.tsv", sep="\t", dtype={"date": str})
Lo = pd.read_csv(TO + "libraries.tsv.halfpair", sep="\t", dtype={"date": str})
lib = Lo.merge(Ln, on=["name", "mark", "age", "genotype", "date"], suffixes=("_old", "_new"))
lib["ratio_readable"] = lib.readable_total_old / lib.readable_total_new
lib.to_csv(RES / "libraries_compare.tsv", sep="\t", index=False, float_format="%.6f")
ad = lib[lib.age == "adult"]
guard("adult readable totals and paths identical", bool((ad.readable_total_old == ad.readable_total_new).all() and (ad.path_old == ad.path_new).all()))
p12 = lib[lib.age == "P12"]
print("P12 readable total ratio old/new", round(p12.ratio_readable.min(), 4), round(p12.ratio_readable.max(), 4))

Cn = pd.read_csv(T + "peak_counts.tsv.gz", sep="\t", index_col=0)
Co = pd.read_csv(TO + "peak_counts.tsv.gz.halfpair", sep="\t", index_col=0, compression="gzip")
adult_cols = list(ad.name)
guard("adult peak counts identical", bool(Cn.index.equals(Co.index) and (Cn[adult_cols] == Co[adult_cols]).all().all()))
p12_cols = list(p12.name)
pc_ratio = (Co[p12_cols].sum() / Cn[p12_cols].sum())
print("P12 summed peak-count ratio old/new", round(pc_ratio.min(), 4), round(pc_ratio.max(), 4))

En = pd.read_csv(T + "element_effects.tsv.gz", sep="\t", index_col=0)
Eo = pd.read_csv(TO + "element_effects.tsv.gz.halfpair", sep="\t", index_col=0, compression="gzip")
acol = ["adult_ub", "adult_ac", "ctrl_adult_ub_cpm", "ctrl_adult_ac_cpm", "base_ok"]
guard("element_effects adult columns identical", bool(En.index.equals(Eo.index) and all(np.allclose(En[c].astype(float), Eo[c].astype(float), rtol=0, atol=1e-12) for c in acol)))
er = []
for c in ["p12_ub", "p12_ac", "ctrl_dev_ub", "ctrl_dev_ac"]:
    b = En.base_ok
    er.append({"column": c, "pearson_r_old_new_base_ok": float(np.corrcoef(Eo.loc[b, c], En.loc[b, c])[0, 1]),
               "mean_old": float(Eo.loc[b, c].mean()), "mean_new": float(En.loc[b, c].mean())})
ER = pd.DataFrame(er); ER.to_csv(RES / "element_effects_compare.tsv", sep="\t", index=False, float_format="%.6f")
print(ER.round(4).to_string(index=False))

Gn = pd.read_csv(T + "heldout_groups.tsv", sep="\t")
Go = pd.read_csv(TO + "heldout_groups.tsv.halfpair", sep="\t")
G = Go.merge(Gn, on=["ub_sel", "ac_sel", "group"], suffixes=("_old", "_new"))
guard("heldout_groups same rows", len(G) == len(Go) == len(Gn))
gg = G.dropna(subset=["adult_ub_heldout_old"])
guard("heldout_groups n and adult held-out effects identical",
      bool((G.n_old == G.n_new).all() and np.allclose(gg.adult_ub_heldout_old, gg.adult_ub_heldout_new, atol=1e-12)
           and np.allclose(gg.adult_ac_heldout_old, gg.adult_ac_heldout_new, atol=1e-12)))
G.to_csv(RES / "heldout_groups_compare.tsv", sep="\t", index=False, float_format="%.6f")


def long_summary(path):
    S = pd.read_csv(path, sep="\t", header=[0, 1], index_col=0)
    S = S.stack(0, future_stack=True) if hasattr(S, "stack") else S
    S.index.names = ["group", "quantity"]
    return S.reset_index()


So = long_summary(TO + "heldout_summary.tsv.halfpair")
Sn = long_summary(T + "heldout_summary.tsv")
S = So.merge(Sn, on=["group", "quantity"], suffixes=("_old", "_new"))
for st in ["mean", "min", "max"]:
    S[f"{st}_change"] = S[f"{st}_new"] - S[f"{st}_old"]
S.to_csv(RES / "heldout_summary_compare.tsv", sep="\t", index=False, float_format="%.6f")
A = pd.read_csv(AUDIT + "_summary.tsv", sep="\t", header=[0, 1], index_col=0)  # temporal_audit on new counts


def s(group, q, stat="mean", which="new"):
    r = S[(S.group == group) & (S.quantity == q)]
    if len(r) != 1:
        raise KeyError((group, q))
    return float(r[f"{stat}_{which}"].iloc[0])


# audit check: held-out-control ctrl_dev in the audit equals the fixed temporal.py
for g in ["canonical_ubUp_acDown", "neither", "ubUp_acFlat", "acDown_ubFlat", "ubUp_acUp"]:
    for m in ["ub", "ac"]:
        a = float(A.loc[g, (f"ctrl_dev_{m}_heldout_ctrls", "mean")])
        guard(f"temporal_audit ctrl_dev_{m}_heldout_ctrls == fixed temporal.py ({g})", abs(a - s(g, f"ctrl_dev_{m}")) < 1e-12, f"{a:.6f} vs {s(g, f'ctrl_dev_{m}'):.6f}")
        guard(f"temporal_audit reproduces p12_{m} ({g})", abs(float(A.loc[g, (f"p12_{m}", "mean")]) - s(g, f"p12_{m}")) < 1e-12)

Dn = pd.read_csv(T + "effects_by_date.tsv", sep="\t", dtype={"date": str})
Do = pd.read_csv(TO + "effects_by_date.tsv.halfpair", sep="\t", dtype={"date": str})
D = Do.merge(Dn, on=["mark", "age", "date", "group"], suffixes=("_old", "_new"))
D["change"] = D.effect_new - D.effect_old
D.to_csv(RES / "effects_by_date_compare.tsv", sep="\t", index=False, float_format="%.6f")
da = D[D.age == "adult"]
guard("effects_by_date adult rows identical", bool(np.allclose(da.effect_old, da.effect_new, atol=1e-12) and (da.n_old == da.n_new).all()))
dp = D[D.age == "P12"]
print("P12 per-date effects: max |change|", round(dp.change.abs().max(), 4), "sign changes", int((np.sign(dp.effect_old) != np.sign(dp.effect_new)).sum()))

LSo = pd.read_csv(TO + "level_strata.tsv.halfpair", sep="\t")
LSn = pd.read_csv(T + "level_strata.tsv", sep="\t")
lo = LSo.groupby(["stratifier", "q"]).mean(numeric_only=True).reset_index()
ln = LSn.groupby(["stratifier", "q"]).mean(numeric_only=True).reset_index()
lo["stratifier_new"] = lo.stratifier.replace({"ctrl_ac_level": "ctrl_ac_level_onedate"})
LS = lo.merge(ln, left_on=["stratifier_new", "q"], right_on=["stratifier", "q"], suffixes=("_old", "_new"))
LS.to_csv(RES / "level_strata_compare.tsv", sep="\t", index=False, float_format="%.6f")
PDn = pd.read_csv(UR + "figure_panelD.tsv", sep="\t", index_col=0)
PDo = pd.read_csv(URO + "figure_panelD.tsv.halfpair", sep="\t", index_col=0)
guard("panel D identical", bool(np.allclose(PDn.to_numpy(), PDo.to_numpy(), atol=1e-12)))
acs = ln[ln.stratifier == "ctrl_ac_level_onedate"].set_index("q")
guard("level_strata held-out H3K27ac stratifier reproduces panel D (ub and ac)",
      bool(np.allclose(acs.ub_eff_heldout, PDn.ub, atol=1e-12) and np.allclose(acs.ac_eff, PDn.ac, atol=1e-12)))

# summit profiles (adult only): rerun must be identical
SZn = pd.read_csv(T + "summit_zone_effects.tsv", sep="\t")
SZo = pd.read_csv(TO + "summit_zone_effects.tsv.halfpair", sep="\t")
guard("summit_zone_effects identical", bool(SZn.shape == SZo.shape and np.allclose(SZn.select_dtypes("number"), SZo.select_dtypes("number"), atol=1e-12)))

# ---------------- compartment (O3) ----------------
for m in ["ub", "ac"]:
    a = pd.read_csv(CM + f"counts_{m}.tsv.gz", sep="\t", dtype={"unit": str})
    b = pd.read_csv(CMO + f"counts_{m}.tsv.gz.halfpair", sep="\t", dtype={"unit": str}, compression="gzip")
    k = ["name", "pc_ref", "cls", "pcq", "dist"]
    a_ad = a[a.age == "adult"].sort_values(k).reset_index(drop=True)
    b_ad = b[b.age == "adult"].sort_values(k).reset_index(drop=True)
    guard(f"compartment counts_{m} adult rows identical", a_ad.equals(b_ad))
tn = pd.read_csv(CM + "territory_bins.tsv", sep="\t"); to_ = pd.read_csv(CMO + "territory_bins.tsv.halfpair", sep="\t")
guard("territory_bins identical", tn.equals(to_))
key = ["mark", "age", "table", "pcq", "dist", "pcAB"]
SUn = pd.read_csv(CM + "summary.tsv", sep="\t"); SUo = pd.read_csv(CMO + "summary.tsv.halfpair", sep="\t")
for X in (SUn, SUo):
    X[["dist", "pcAB"]] = X[["dist", "pcAB"]].fillna("")
    X["pcq"] = X.pcq.fillna(-9)
SU = SUo.merge(SUn, on=key, suffixes=("_old", "_new"), how="outer", indicator=True)
SU["change"] = SU.mean_new - SU.mean_old
SU["n_neg_changed"] = SU.n_neg_old != SU.n_neg_new
SU.to_csv(RES / "compartment_summary_compare.tsv", sep="\t", index=False, float_format="%.6f")
guard("compartment summary same cells", bool((SU._merge == "both").all()))
sa = SU[SU.mark.isin(["k4", "me1"]) | ((SU.mark.isin(["ub", "ac"])) & (SU.age == "adult"))]
guard("compartment summary adult public-library cells identical", bool(np.allclose(sa.mean_old, sa.mean_new, atol=1e-12)))
sp = SU[~SU.index.isin(sa.index)]
print("compartment summary P12/RING1B cells:", len(sp), "max |change|", round(sp.change.abs().max(), 4),
      "n_neg changes", int(sp.n_neg_changed.sum()))
mk = ["focal", "pc", "mark", "age"]
MCn = pd.read_csv(CM + "matched_contrasts.tsv", sep="\t"); MCo = pd.read_csv(CMO + "matched_contrasts.tsv.halfpair", sep="\t")
MC = MCo.merge(MCn, on=mk, suffixes=("_old", "_new"), how="outer", indicator=True)
MC["change"] = MC.mean_new - MC.mean_old
MC["n_neg_changed"] = MC.n_neg_old != MC.n_neg_new
MC.to_csv(RES / "compartment_matched_compare.tsv", sep="\t", index=False, float_format="%.6f")
guard("matched contrasts same cells", bool((MC._merge == "both").all()))
ma = MC[MC.mark.isin(["k4", "me1"]) | ((MC.mark.isin(["ub", "ac"])) & (MC.age == "adult"))]
guard("matched contrasts adult public-library cells identical", bool(np.allclose(ma.mean_old, ma.mean_new, atol=1e-12)))
mp = MC[~MC.index.isin(ma.index)]
print("matched P12/RING1B cells:", len(mp), "max |change|", round(mp.change.abs().max(), 4), "n_neg changes", int(mp.n_neg_changed.sum()))

# ---------------- unaffected downstream (data identical) ----------------
for f in ["hox_snr_check.tsv", "figure_polycomb_data.tsv"]:
    a = pd.read_csv(UR + f, sep="\t"); b = pd.read_csv(URO + f + ".halfpair", sep="\t")
    num_ok = a.shape == b.shape and np.allclose(a.select_dtypes("number"), b.select_dtypes("number"), atol=1e-12, equal_nan=True)
    guard(f"{f} identical", bool(num_ok and a.select_dtypes(exclude="number").equals(b.select_dtypes(exclude="number"))))

# ---------------- number_changes.tsv ----------------
rows = []


def add(quantity, quoted, o, n, source, reason, evidence, note="", r260810=""):
    rows.append({"quantity": quantity, "quoted_as": quoted, "old": o, "new": n, "source": source,
                 "reason_for_change": reason, "evidence": evidence, "note": note, "ring1b_260810_pairs_only_new": r260810})


# RING1B on the three 260810 pairs only (PI note), from ring1b_260810.py (run before this script)
RM = pd.read_csv(RES / "ring1b_matched_all4_vs_260810.tsv", sep="\t")
RM = RM[(RM.version == "fullpair") & (RM.pairs == "260810_only")].set_index(["focal", "pc"])
RO = pd.read_csv(RES / "ring1b_other_assays_all4_vs_260810.tsv", sep="\t")
RO = RO[RO.pairs == "260810_only"].set_index("quantity")


def r_m(focal, pc):
    r = RM.loc[(focal, pc)]
    return f"{r['mean']:+.3f} [{int(r.n_neg)}/{int(r.n_units)}]"


def RO_all(q):
    a = pd.read_csv(RES / "ring1b_other_assays_all4_vs_260810.tsv", sep="\t")
    r = a[(a.pairs == "all4") & (a.quantity == q)].iloc[0]
    return f"{r['mean']:+.3f} [{int(r.n_neg)}/{int(r.n_units)}]"


def r_o(q):
    r = RO.loc[q]
    return f"{r['mean']:+.3f} [{int(r.n_neg)}/{int(r.n_units)}]"


def f3(x):
    return f"{x:+.3f}"


def rng(g, q, which):
    return f"{s(g, q, 'min', which):+.3f} to {s(g, q, 'max', which):+.3f}"


R_OP = "OPUS_REPORT.md"; R_RD = "investigations/ub_composition/README.md"; R_HY = "memory/hypotheses.md (O2/O3 entries)"
EV_T = "results/heldout_summary_compare.tsv"
can = "canonical_ubUp_acDown"
FR = "full-pair P12 fragments"
for q, lab, quoted, src in [("p12_ub", "P12 H2AK119ub gain at canonical elements, mean of 36 splits", "+0.46 / +0.457", R_HY),
                            ("p12_ac", "P12 H3K27ac loss at canonical elements, mean of 36 splits", "-0.43 / -0.426", R_HY)]:
    add(lab, quoted, f3(s(can, q, "mean", "old")), f3(s(can, q, "mean", "new")), src, FR, EV_T)
    add(lab.replace("mean of 36 splits", "range over splits"), "0.42-0.48" if q == "p12_ub" else "-0.38 to -0.45",
        rng(can, q, "old"), rng(can, q, "new"), f"{R_OP} finding 2", FR, EV_T)
for q, lab, quoted in [("adult_ub_heldout", "Held-out adult H2AK119ub gain at canonical elements (mean; range)", "+1.00; 0.83-1.13"),
                       ("adult_ac_heldout", "Held-out adult H3K27ac loss at canonical elements (mean; range)", "-1.30; -1.02 to -1.59")]:
    add(lab, quoted, f"{f3(s(can, q, 'mean', 'old'))}; {rng(can, q, 'old')}", f"{f3(s(can, q, 'mean', 'new'))}; {rng(can, q, 'new')}",
        f"{R_OP} finding 2; {R_HY}", "none (adult only)", EV_T)
for q, aq, lab, quoted in [("p12_ub", "adult_ub_heldout", "P12 fraction of held-out adult H2AK119ub gain (canonical)", "46% / about 46%"),
                           ("p12_ac", "adult_ac_heldout", "P12 fraction of held-out adult H3K27ac loss (canonical)", "33% / about 33%")]:
    fo = s(can, q, "mean", "old") / s(can, aq, "mean", "old"); fn = s(can, q, "mean", "new") / s(can, aq, "mean", "new")
    add(lab, quoted, f"{100 * fo:.1f}%", f"{100 * fn:.1f}%", f"{R_OP} finding 2 and findings table; {R_RD} summary 2 ('about half')", FR, EV_T,
        "ratio of means over the 36 splits")
add("Canonical elements, n (mean over splits)", "about 3,650", f"{s(can, 'n', 'mean', 'old'):.0f}", f"{s(can, 'n', 'mean', 'new'):.0f}", R_OP, "none (adult selection)", EV_T)
for g, lab, quoted in [("ubUp_acFlat", "ub-up/ac-flat elements at P12: ub; ac (n)", "+0.33; -0.09 (~960)"),
                       ("acDown_ubFlat", "ac-down/ub-flat elements at P12: ub; ac (n)", "+0.14; -0.21 (~600)")]:
    add(lab, quoted, f"{f3(s(g, 'p12_ub', 'mean', 'old'))}; {f3(s(g, 'p12_ac', 'mean', 'old'))} ({s(g, 'n', 'mean', 'old'):.0f})",
        f"{f3(s(g, 'p12_ub', 'mean', 'new'))}; {f3(s(g, 'p12_ac', 'mean', 'new'))} ({s(g, 'n', 'mean', 'new'):.0f})", R_HY, FR, EV_T)
# ctrl_dev in three stages: old (half pairs, all controls) -> fragments only (full pairs, all controls) -> new (full pairs, held-out controls)
for g, gl in [(can, "canonical"), ("neither", "neither (unchanged elements)")]:
    for m, quoted in [("ac", "+1.44 (canonical) vs +0.83 (neither)"), ("ub", "+0.42 (canonical) vs +0.13 (neither)")]:
        frag_only = float(A.loc[g, (f"ctrl_dev_{m}", "mean")])
        add(f"Control developmental change, {'H3K27ac' if m == 'ac' else 'H2AK119ub'}, {gl}", quoted,
            f3(s(g, f"ctrl_dev_{m}", "mean", "old")), f3(s(g, f"ctrl_dev_{m}", "mean", "new")), R_HY,
            "full-pair P12 fragments AND held-out adult controls (CM-F3)", "results/heldout_summary_compare.tsv; results/temporal_audit_newcounts_summary.tsv",
            f"fragments only (all adult controls, full pairs): {frag_only:+.3f}")
# per-date P12 canonical
for m, quoted in [("ub", "+0.43 / +0.49"), ("ac", "-0.48 / -0.39")]:
    r = D[(D.mark == m) & (D.age == "P12") & (D.group == "canonical")].sort_values("date")
    add(f"P12 per-date canonical {'H2AK119ub' if m == 'ub' else 'H3K27ac'} (2023-08-15 / 2024-12-06)", quoted,
        " / ".join(f3(x) for x in r.effect_old), " / ".join(f3(x) for x in r.effect_new), f"{R_HY} (O2 outcome)", FR, "results/effects_by_date_compare.tsv",
        "groups selected on all adult dates (display only)")
# level strata
lso = lo.set_index(["stratifier", "q"]); lsn = ln.set_index(["stratifier", "q"])
add("H3K27ac loss by control H3K27ac decile, level_strata (decile 1 -> 10)", "-0.06 to -0.41 (ac loss rises with level)",
    f"{lso.loc[('ctrl_ac_level', 0), 'ac_eff']:+.3f} -> {lso.loc[('ctrl_ac_level', 9), 'ac_eff']:+.3f} (min {lso.loc['ctrl_ac_level'].ac_eff.min():+.3f})",
    f"{lsn.loc[('ctrl_ac_level_onedate', 0), 'ac_eff']:+.3f} -> {lsn.loc[('ctrl_ac_level_onedate', 9), 'ac_eff']:+.3f} (min {lsn.loc['ctrl_ac_level_onedate'].ac_eff.min():+.3f})",
    f"{R_HY} (O1 activity scaling, 10:31)", "held-out H3K27ac stratifier and change (CM-F4)", "results/level_strata_compare.tsv",
    "new values equal panel D (figure_panelD.tsv)")
add("H2AK119ub gain by control H3K27ac decile, level_strata (decile 1 -> 10)", "+0.06 to +0.44",
    f"{lso.loc[('ctrl_ac_level', 0), 'ub_eff_heldout']:+.3f} -> {lso.loc[('ctrl_ac_level', 9), 'ub_eff_heldout']:+.3f}",
    f"{lsn.loc[('ctrl_ac_level_onedate', 0), 'ub_eff_heldout']:+.3f} -> {lsn.loc[('ctrl_ac_level_onedate', 9), 'ub_eff_heldout']:+.3f}",
    f"{R_HY} (O1 activity scaling, 10:31)", "held-out H3K27ac stratifier (CM-F4)", "results/level_strata_compare.tsv")
add("H2AK119ub gain by control H2AK119ub decile (disjoint dates), range of decile means", "+0.23 to +0.31",
    f"{lso.loc['ctrl_ub_level_seldates'].ub_eff_heldout.min():+.3f} to {lso.loc['ctrl_ub_level_seldates'].ub_eff_heldout.max():+.3f}",
    f"{lsn.loc['ctrl_ub_level_seldates'].ub_eff_heldout.min():+.3f} to {lsn.loc['ctrl_ub_level_seldates'].ub_eff_heldout.max():+.3f}",
    f"{R_HY} (O1 activity scaling, 10:31)", "none", "results/level_strata_compare.tsv")
add("Panel D H2AK119ub gain, decile 1 -> 10", "+0.08 -> +0.46", f"{PDo.ub.iloc[0]:+.3f} -> {PDo.ub.iloc[-1]:+.3f}", f"{PDn.ub.iloc[0]:+.3f} -> {PDn.ub.iloc[-1]:+.3f}",
    f"{R_OP} finding 2 and table; {R_RD} summary 2", "none (adult only)", "investigations/ub_composition/results/figure_panelD.tsv (+ superseded copy)")
add("Panel D H3K27ac change, decile 1 -> 10 (most negative)", "-0.12 to -0.42", f"{PDo.ac.iloc[0]:+.3f} -> {PDo.ac.iloc[-1]:+.3f} (min {PDo.ac.min():+.3f})",
    f"{PDn.ac.iloc[0]:+.3f} -> {PDn.ac.iloc[-1]:+.3f} (min {PDn.ac.min():+.3f})", f"{R_OP} finding 2", "none (adult only)", "figure_panelD.tsv")
z = SZn.set_index(["mark", "len", "zone"])
zo = SZo.set_index(["mark", "len", "zone"])
add("Summit profiles: ub mononucleosomal center / flank / mid / far", "+0.25 / +0.42 / +0.48 / +0.38",
    " / ".join(f"{zo.loc[('ub', 'mono', k), 'log2_mut_ctrl_mean']:+.3f}" for k in ["center", "flank", "mid", "far"]),
    " / ".join(f"{z.loc[('ub', 'mono', k), 'log2_mut_ctrl_mean']:+.3f}" for k in ["center", "flank", "mid", "far"]),
    R_HY, "none (adult only)", "temporal_order/results/summit_zone_effects.tsv")
# compartment matched
mci = MC.set_index(mk)
def mcv(focal, pc, mark, age, which):
    r = mci.loc[(focal, pc, mark, age)]
    return f"{r[f'mean_{which}']:+.3f} [{int(r[f'n_neg_{which}'])}/{int(r[f'n_units_{which}'])}]"
for focal, pc, mark, age, lab, quoted, src in [
        ("me3_only", "all", "ring1b", "adult", "RING1B domains minus quiet, matched, all", "-0.42 (3/4)", f"{R_RD} interpretation; {R_HY} O3"),
        ("me3_only", "A(q3-4)", "ring1b", "adult", "RING1B domains minus quiet, matched, A", "-0.60", f"{R_HY} O3"),
        ("me3_only", "B(q0-1)", "ring1b", "adult", "RING1B domains minus quiet, matched, B", "-0.18", f"{R_HY} O3"),
        ("active", "all", "ring1b", "adult", "RING1B active minus quiet, matched", "-0.50 (4/4)", f"{R_HY} O3"),
        ("me3_only", "all", "me3", "P12", "P12 H3K27me3 domains minus quiet, matched, all", "-0.54 (2/2 dates)", f"{R_RD} interpretation; {R_HY} O3"),
        ("me3_only", "A(q3-4)", "me3", "P12", "P12 H3K27me3 domains minus quiet, matched, A", "-0.56", f"{R_HY} O3"),
        ("me3_only", "B(q0-1)", "me3", "P12", "P12 H3K27me3 domains minus quiet, matched, B", "-0.50", f"{R_HY} O3"),
        ("me3_only", "all", "ub", "P12", "P12 H2AK119ub domains minus quiet, matched, all", "'weak versions only'", f"{R_HY} O3"),
        ("me3_only", "A(q3-4)", "ub", "P12", "P12 H2AK119ub domains minus quiet, matched, A", "not quoted", "-"),
        ("me3_only", "B(q0-1)", "ub", "P12", "P12 H2AK119ub domains minus quiet, matched, B", "not quoted", "-"),
        ("me3_only", "A(q3-4)", "ub", "adult", "Adult H2AK119ub domains minus quiet, matched, A", "-0.15", f"{R_OP} table; {R_RD} summary 3"),
        ("me3_only", "B(q0-1)", "ub", "adult", "Adult H2AK119ub domains minus quiet, matched, B", "+0.21", f"{R_OP} table; {R_RD} summary 3")]:
    add(lab, quoted, mcv(focal, pc, mark, age, "old"), mcv(focal, pc, mark, age, "new"), src,
        "none (adult public libraries)" if age == "adult" and mark != "ring1b" else FR, "results/compartment_matched_compare.tsv",
        "mean [n_neg/n_units]; RING1B units are same-run pairs (all four)" if mark == "ring1b" else "mean [n_neg/n_units]",
        r_m(focal, pc) if mark == "ring1b" else "")
add("All P12 and RING1B compartment-matched cells (64)", "-", "-", f"max |change| {mp.change.abs().max():.4f}; n_neg changes {int(mp.n_neg_changed.sum())}",
    "compartment/matched_contrasts.tsv", FR, "results/compartment_matched_compare.tsv")
add("All P12 and RING1B unmatched compartment cells (summary.tsv)", "-", "-", f"{len(sp)} cells; max |change| {sp.change.abs().max():.4f}; n_neg changes {int(sp.n_neg_changed.sum())}",
    "compartment/summary.tsv", FR, "results/compartment_summary_compare.tsv")
# unaffected other_assays-derived numbers (identical data files)
hx = pd.read_csv(UR + "hox_snr_check.tsv", sep="\t")
hg = hx.groupby("assay").adj_hox.mean()
for a_, quoted in [("H2AK119ub_adult_reference", "-1.16"), ("H2AK119ub_P12", "-0.88"), ("RING1B_adult", "-0.34"), ("H3K27me3_P12", "-0.27"), ("H3K27me3_adult", "-0.02")]:
    add(f"Hox after signal-fraction scaling, {a_}", quoted, f"{hg[a_]:+.3f}", f"{hg[a_]:+.3f}", f"{R_OP}; {R_HY}", "none: other_assays full-pair route, not opus/fragments",
        "investigations/ub_composition/results/hox_snr_check.tsv (identical rerun)", r260810=r_o("hox_scaled") if a_ == "RING1B_adult" else "")
add("Hox raw share change, RING1B_adult", "-0.66", f"{RO_all('hox_raw')}", f"{RO_all('hox_raw')}", R_OP, "none: other_assays full-pair route",
    "other_assays/results/hox_pair_effects.tsv", r260810=r_o("hox_raw"))
kn = pd.read_csv(U + "other_assays/results/key_numbers.tsv", sep="\t")
kr = kn[(kn.assay == "RING1B_adult") & (kn.route == "pairs")].set_index("quantity")["mean"] if "route" in kn.columns else None
if kr is not None:
    for q, quoted in [("adj_me3_only", "-0.05"), ("adj_hox", "-0.34"), ("adj_ov_down", "-0.20"), ("adj_ov_up", "+0.40")]:
        add(f"RING1B after signal-fraction scaling: {q}", quoted, f"{kr[q]:+.3f}", f"{kr[q]:+.3f}", R_OP + " findings table; " + R_RD,
            "none: other_assays full-pair route", "other_assays/results/key_numbers.tsv (byte-identical in the scratch replay)",
            r260810=r_o("hox_scaled" if q == "adj_hox" else q))
for assay, q, quoted in [("H2AK119ub_P12", "ov_up", "+0.34"), ("H2AK119ub_P12", "ov_down", "-0.14"), ("H2AK119ub_P12", "hox", "-0.45"),
                         ("H3K27me3_P12", "quiet", "+0.20")]:
    v = kn[(kn.assay == assay) & (kn.route == "pairs") & (kn.quantity == q)].iloc[0]
    cell = f"{v['mean']:+.3f} [{int(v.n_negative)}/{int(v.n_units)}]"
    add(f"P12 class share effect (other_assays, raw share), {assay} {q}", quoted, cell, cell, f"{R_OP} Polycomb figure notes; {R_HY}",
        "none: other_assays full-pair route", "other_assays/results/key_numbers.tsv (byte-identical in the scratch replay)")
pdat = pd.read_csv(UR + "figure_polycomb_data.tsv", sep="\t")
add("Polycomb figure data (panel x class rows)", "-", f"{len(pdat)} rows", f"{len(pdat)} rows", R_OP + " Polycomb figure",
    "none: other_assays full-pair route", "results/figure_polycomb_data.tsv vs superseded copy")
NC = pd.DataFrame(rows)
NC["changed"] = np.where(NC.old == NC.new, "no", "yes")
NC.loc[NC.old == "-", "changed"] = "see note"
NC = NC[["quantity", "quoted_as", "old", "new", "changed", "source", "reason_for_change", "evidence", "note", "ring1b_260810_pairs_only_new"]]
NC.to_csv(OUTDIR / "number_changes.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(NC[["quantity", "old", "new", "changed"]].to_string(index=False))
print("guard failures:", guard_fail)
if guard_fail:
    sys.exit(1)
