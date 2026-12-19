# research/reviews/opus_audit/code_delegates_2/code/compare_other_assays.py
"""Recompute pair effects from the independent recount and compare with other_assays outputs.

Reads results/recount_cells.tsv and results/recount_territory.tsv (recount_other_assays.py) and the
original other_assays tables pair_table.tsv, class_overlay_snr.tsv, hox_pair_effects.tsv. Writes a
long comparison table with absolute differences. Fails if any compared value differs by more than TOL.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2")
OA = Path("/data2/codex/research/investigations/ub_composition/other_assays/results")
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = ["none", "up", "down", "invariant"]
TOL = 1e-3


def shares(C, T):
    cells = {f"{c}__{o}": C[f"n_{c}__{o}"] for c in CLS7 for o in OV}
    tot = sum(cells.values())
    s = {k: v / tot for k, v in cells.items()}
    for c in CLS7:
        s[c] = sum(s[f"{c}__{o}"] for o in OV)
    s["quiet"] = s["quiet_inter"] + s["quiet_genic"]
    # overlay shares: numerator includes overlay fragments in unreadable bins, as in the original
    # (counts.py tallies ovl regardless of class); denominator is the readable total.
    for o in ["up", "down", "invariant"]:
        s[f"ov_{o}"] = sum(C[f"n_{c}__{o}"] for c in CLS7 + ["unreadable"]) / tot
    s["hox"] = C["n_hox"] / tot
    tb = {f"{r['class']}__{r.overlay}": r.bins for _, r in T.iterrows()}
    rb = T.readable_bins.iloc[0]
    t = {k: tb[k] / rb for k in tb}
    for c in CLS7:
        t[c] = sum(t[f"{c}__{o}"] for o in OV)
    t["quiet"] = t["quiet_inter"] + t["quiet_genic"]
    for o in ["up", "down", "invariant"]:
        t[f"ov_{o}"] = sum(tb[f"{c}__{o}"] for c in CLS7 + ["unreadable"]) / rb
    t["hox"] = T.hox_readable_bins.iloc[0] / rb
    return pd.DataFrame(s), t


def main():
    C = pd.read_csv(HERE / "results/recount_cells.tsv", sep="\t", dtype={"pair": str, "date": str})
    T = pd.read_csv(HERE / "results/recount_territory.tsv", sep="\t")
    S, t = shares(C, T)
    S = pd.concat([C[["assay", "sample", "genotype", "pair"]], S], axis=1)
    rows = []
    for (a, p), sub in S.groupby(["assay", "pair"]):
        c = sub[sub.genotype == "ctrl"].iloc[0]
        m = sub[sub.genotype == "mut"].iloc[0]
        r = {"assay": a, "pair": p}
        keys = [k for k in S.columns if k not in ("assay", "sample", "genotype", "pair")]
        for k in keys:
            r[f"raw::{k}"] = np.log2(m[k] / c[k]) if c[k] > 0 and m[k] > 0 else np.nan
        Rq = (m["quiet"] - t["quiet"]) / (c["quiet"] - t["quiet"])
        r["R_quiet"] = Rq
        for k in keys:
            e = c[k] / t[k]
            R = (m[k] - t[k]) / (c[k] - t[k])
            r[f"e_ctrl::{k}"] = e
            r[f"adj::{k}"] = np.log2(R / Rq) if (R > 0 and Rq > 0) else np.nan
        r["closure_me3_only"] = np.log2((1 - m["me3_only"]) / (1 - c["me3_only"]))
        rows.append(r)
    P = pd.DataFrame(rows)
    P.to_csv(HERE / "results/recount_pair_effects.tsv", sep="\t", index=False, float_format="%.6g")

    comp = []
    # 1. pair_table.tsv (pairs route): class raw effects, hox, adj, closure
    pt = pd.read_csv(OA / "pair_table.tsv", sep="\t")
    pt = pt[pt.route == "pairs"]
    m1 = {"quiet_inter": "raw::quiet_inter", "quiet_genic": "raw::quiet_genic", "quiet": "raw::quiet",
          "flank": "raw::flank", "ub_other": "raw::ub_other", "active": "raw::active", "bivalent": "raw::bivalent",
          "me3_only": "raw::me3_only", "ov_up": "raw::ov_up", "ov_down": "raw::ov_down", "hox": "raw::hox",
          "R_quiet": "R_quiet", "adj_me3_only": "adj::me3_only", "adj_active": "adj::active",
          "adj_bivalent": "adj::bivalent", "adj_ub_other": "adj::ub_other", "adj_ov_up": "adj::ov_up",
          "adj_ov_down": "adj::ov_down", "adj_hox": "adj::hox", "closure_me3_only": "closure_me3_only"}
    for _, r in pt.iterrows():
        mine = P[(P.assay == r.assay) & (P.pair == r.unit)]
        if len(mine) != 1:
            comp.append(dict(source="pair_table", assay=r.assay, pair=r.unit, quantity="ROW", original=np.nan, recount=np.nan,
                             absdiff=np.inf))
            continue
        mine = mine.iloc[0]
        for o, k in m1.items():
            if pd.isna(r[o]):
                continue  # original blanked (enrichment < 1.5) or undefined
            comp.append(dict(source="pair_table", assay=r.assay, pair=r.unit, quantity=o, original=r[o], recount=mine[k],
                             absdiff=abs(r[o] - mine[k])))
    # 2. class_overlay_snr.tsv: raw and adj per cell
    cs = pd.read_csv(OA / "class_overlay_snr.tsv", sep="\t")
    for _, r in cs.iterrows():
        mine = P[(P.assay == r.assay) & (P.pair == r.pair)].iloc[0]
        for col in cs.columns:
            if col.startswith("raw__") or col.startswith("adj__") or col.startswith("e_ctrl__"):
                kind, cell = col.split("__", 1)
                k = {"raw": "raw::", "adj": "adj::", "e_ctrl": "e_ctrl::"}[kind] + cell
                if pd.isna(r[col]):
                    continue
                comp.append(dict(source="class_overlay_snr", assay=r.assay, pair=r.pair, quantity=col, original=r[col],
                                 recount=mine[k], absdiff=abs(r[col] - mine[k])))
    D = pd.DataFrame(comp)
    D.to_csv(HERE / "results/recount_vs_original.tsv", sep="\t", index=False, float_format="%.6g")
    print("compared values:", len(D))
    print(D.groupby(["source", "assay"]).absdiff.agg(["count", "max"]).to_string())
    bad = D[D.absdiff > TOL]
    print("values differing by more than", TOL, ":", len(bad))
    if len(bad):
        print(bad.sort_values("absdiff", ascending=False).head(40).to_string())
    # Headline means (pairs) for the claims under audit
    def mean(a, k):
        return P[P.assay == a][k].mean(), P[P.assay == a][k].to_numpy().round(3).tolist()
    for a, ks in [("H3K27me3_adult", ["raw::me3_only", "raw::ov_up", "raw::active", "raw::quiet", "raw::active__up",
                                      "raw::active__none", "raw::ub_other__up", "raw::ub_other__invariant",
                                      "adj::me3_only", "closure_me3_only"]),
                  ("RING1B_adult", ["adj::ov_up", "adj::hox", "adj::ov_down", "adj::me3_only", "R_quiet", "raw::quiet",
                                    "adj::bivalent__down", "adj::me3_only__up"]),
                  ("H2AK119ub_adult_reference", ["adj::me3_only", "raw::me3_only", "raw::quiet", "adj::hox"]),
                  ("H2AK119ub_P12", ["raw::ov_up", "raw::ov_down", "raw::hox", "adj::hox"]),
                  ("H3K27me3_P12", ["raw::me3_only", "adj::hox"])]:
        for k in ks:
            v, lst = mean(a, k)
            print(f"{a:28s} {k:28s} mean {v:+.4f} pairs {lst}")
    if len(bad):
        raise SystemExit("discrepancies above tolerance")


if __name__ == "__main__":
    main()
