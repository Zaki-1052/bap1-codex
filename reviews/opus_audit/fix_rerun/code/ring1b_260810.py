# research/reviews/opus_audit/fix_rerun/code/ring1b_260810.py
"""RING1B class effects on all four same-run pairs vs the three 260810 pairs only (PI note: use only the
260810 pairs; the 260430 pair is a separate preparation).

1. Compartment-matched contrasts (logic copied from investigations/ub_composition/code/compartment_matched.py,
   with an optional unit filter), on the half-pair (superseded) and full-pair (rerun) compartment counts.
   Anchor: with all units the copy must reproduce the corresponding matched_contrasts.tsv exactly.
2. Unmatched compartment tables for RING1B (copy of compartment_summary.py effects(), unit filter).
3. other_assays results (full-pair route; not affected by the bam_fragments fix): raw class shares
   (unit_effects.tsv, pairs route, unique fragments, pair units), signal-fraction-scaled values
   (snr_diagnostic.tsv), Hox raw and scaled (hox_pair_effects.tsv, results/hox_snr_check.tsv).
Usage: python ring1b_260810.py OUTDIR
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(sys.argv[1])
U = "/data2/codex/research/investigations/ub_composition/"
CNEW = U + "compartment/"
COLD = U + "compartment/superseded/"


def load_counts(folder, suffix):
    files = sorted(glob.glob(folder + "counts_*.tsv.gz" + suffix))
    if suffix:
        # superseded copies exist only for the four reran marks; k4 and me1 (adult public libraries only)
        # were not rerun, so the half-pair state uses their current files.
        files += [CNEW + "counts_k4.tsv.gz", CNEW + "counts_me1.tsv.gz"]
    if len(files) != 6:
        raise FileNotFoundError(f"expected 6 count files, got {files}")
    return pd.concat([pd.read_csv(f, sep="\t", dtype={"unit": str}, compression="gzip") for f in files])  # .gz.halfpair needs explicit gzip


def matched(Call, T, units=None):
    """compartment_matched.py logic; `units` restricts the units before any computation."""
    C = Call[(Call.cls != "unreadable") & (Call.pc_ref == "adultPC1") & (Call.pcq >= 0)].copy()
    if units is not None:
        C = C[~C.mark.eq("ring1b") | C.unit.isin(units)]
    tot = C.groupby("name").n.sum()
    C["cls2"] = C.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    g = C.groupby(["name", "mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).n.sum().reset_index()
    g["l"] = np.log2((g.n + 0.5) / g.name.map(tot))
    m = g.groupby(["mark", "age", "unit", "genotype", "cls2", "pcq", "dist"]).l.mean().unstack("genotype").dropna()
    m["eff"] = m.mut - m.ctrl
    e = m.eff.unstack("cls2")
    T = T.copy()
    T["cls2"] = T.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})
    TT = T.groupby(["cls2", "pcq", "dist"]).bins.sum()
    rows = []
    for focal in ["me3_only", "active", "ub_other", "flank"]:
        if focal not in e.columns:
            continue
        d = (e[focal] - e["quiet"]).dropna().reset_index()
        d["w"] = [TT.get((focal, q, s), 0) for q, s in zip(d.pcq, d.dist)]
        d = d[d.w > 0]
        for pcAB, sel in [("all", d.pcq >= 0), ("B(q0-1)", d.pcq <= 1), ("mid(q2)", d.pcq == 2), ("A(q3-4)", d.pcq >= 3)]:
            x = d[sel]
            u = x.groupby(["mark", "age", "unit"]).apply(lambda z: np.average(z[0], weights=z.w), include_groups=False).rename("c").reset_index()
            for (mark, age), uu in u.groupby(["mark", "age"]):
                rows.append({"focal": focal, "pc": pcAB, "mark": mark, "age": age, "mean": uu.c.mean(), "min": uu.c.min(),
                             "max": uu.c.max(), "n_units": len(uu), "n_neg": int((uu.c < 0).sum()),
                             "units": ",".join(uu.unit)})
    return pd.DataFrame(rows)


def summary(Call, units=None):
    """compartment_summary.py effects() for RING1B tables, with an optional unit filter."""
    C = Call[(Call.cls != "unreadable") & (Call.mark == "ring1b")].copy()
    if units is not None:
        C = C[C.unit.isin(units)]
    tot = C[C.pc_ref == "adultPC1"].groupby("name").n.sum()
    A = C[C.pc_ref == "adultPC1"]

    def effects(df, keys, label):
        g = df.groupby(["name", "mark", "age", "unit", "genotype"] + keys).n.sum().reset_index()
        g["share"] = g.n / g.name.map(tot)
        g["l"] = np.log2(g.share.clip(lower=1e-12))
        m = g.groupby(["mark", "age", "unit", "genotype"] + keys).l.mean().unstack("genotype").dropna()
        m["eff"] = m["mut"] - m["ctrl"]
        e = m.eff.reset_index()
        s = e.groupby(["mark", "age"] + keys).eff.agg(mean="mean", min="min", max="max", n_units="count",
                                                         n_neg=lambda x: int((x < 0).sum())).reset_index()
        s["table"] = label
        return s
    quiet = A[A.cls.isin(["quiet_inter", "quiet_genic"])]
    return pd.concat([effects(quiet[quiet.pcq >= 0], ["pcq"], "quiet_by_PC1q"), effects(quiet, ["dist"], "quiet_by_dist"),
                      effects(A[(A.cls == "me3_only") & (A.pcq >= 0)], ["pcq"], "me3only_by_PC1q"),
                      effects(A[(A.cls == "active") & (A.pcq >= 0)], ["pcq"], "active_by_PC1q"),
                      effects(A, ["cls"], "by_class")])


R260810 = ["260810_pair1", "260810_pair2", "260810_pair3"]
T = pd.read_csv(CNEW + "territory_bins.tsv", sep="\t")
out_m, out_s = [], []
for version, folder, suffix in [("halfpair", COLD, ".halfpair"), ("fullpair", CNEW, "")]:
    Call = load_counts(folder, suffix)
    for label, units in [("all4", None), ("260810_only", R260810)]:
        M = matched(Call, T, units)
        M = M[M.mark == "ring1b"].assign(version=version, pairs=label)
        out_m.append(M)
        S = summary(Call, units).assign(version=version, pairs=label)
        out_s.append(S)
    # anchor: all units must reproduce the matched_contrasts.tsv written by compartment_matched.py
    ref = pd.read_csv(folder + "matched_contrasts.tsv" + suffix, sep="\t")
    mine = matched(Call, T, None)
    j = ref.merge(mine, on=["focal", "pc", "mark", "age"], suffixes=("_ref", ""))
    dmax = float(np.max(np.abs(j["mean_ref"] - j["mean"])))
    print(version, "anchor rows", len(j), "of", len(ref), "max |diff| mean", dmax, flush=True)
    if len(j) != len(ref) or dmax > 1e-12:
        raise SystemExit(f"anchor failed for {version}")
M = pd.concat(out_m)
S = pd.concat(out_s)
M.to_csv(OUT / "ring1b_matched_all4_vs_260810.tsv", sep="\t", index=False, float_format="%.6f")
S.to_csv(OUT / "ring1b_summary_all4_vs_260810.tsv", sep="\t", index=False, float_format="%.6f")
pd.set_option("display.width", 250)
M["cell"] = M["mean"].round(3).astype(str) + " [" + M.n_neg.astype(str) + "/" + M.n_units.astype(str) + "]"
print(M.pivot_table(index=["focal", "pc"], columns=["version", "pairs"], values="cell", aggfunc="first").to_string())

# 3. other_assays (full-pair route; unaffected by the fix)
OA = U + "other_assays/results/"
ue = pd.read_csv(OA + "unit_effects.tsv", sep="\t", dtype={"unit": str})
ue = ue[(ue.assay == "RING1B_adult") & (ue.route == "pairs") & (ue.dedup == "unique") & (ue.unit_type == "pair")]
sn = pd.read_csv(OA + "snr_diagnostic.tsv", sep="\t", dtype={"unit": str})
sn = sn[(sn.assay == "RING1B_adult|pairs") & (sn.unit_type == "pair")]
hx = pd.read_csv(U + "results/hox_snr_check.tsv", sep="\t")
hx = hx[hx.assay == "RING1B_adult"]
rows = []
for label, keep in [("all4", lambda u: True), ("260810_only", lambda u: str(u).startswith("260810"))]:
    a = ue[ue.unit.map(keep)]
    for c in ["me3_only", "bivalent", "active", "ub_other", "flank", "quiet", "ov_up", "ov_down", "me3_only_minus_quiet", "active_minus_quiet", "ov_down_minus_quiet"]:
        rows.append({"source": "other_assays unit_effects (raw share)", "quantity": c, "pairs": label, "mean": a[c].mean(),
                     "min": a[c].min(), "max": a[c].max(), "n_units": len(a), "n_neg": int((a[c] < 0).sum())})
    b = sn[sn.unit.map(keep)]
    for c in ["adj_me3_only", "adj_active", "adj_bivalent", "adj_ov_up", "adj_ov_down"]:
        rows.append({"source": "other_assays snr_diagnostic (signal-fraction scaled)", "quantity": c, "pairs": label, "mean": b[c].mean(),
                     "min": b[c].min(), "max": b[c].max(), "n_units": len(b), "n_neg": int((b[c] < 0).sum())})
    h = hx[hx.pair.map(keep)]
    for c, col in [("hox_raw", "log2_share_ratio"), ("hox_scaled", "adj_hox")]:
        rows.append({"source": "hox_pair_effects / hox_snr_check", "quantity": c, "pairs": label, "mean": h[col].mean(),
                     "min": h[col].min(), "max": h[col].max(), "n_units": len(h), "n_neg": int((h[col] < 0).sum())})
O = pd.DataFrame(rows)
O.to_csv(OUT / "ring1b_other_assays_all4_vs_260810.tsv", sep="\t", index=False, float_format="%.6f")
print(O.round(3).to_string(index=False))
