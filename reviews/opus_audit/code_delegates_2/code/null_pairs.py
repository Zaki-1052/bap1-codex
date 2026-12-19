# research/reviews/opus_audit/code_delegates_2/code/null_pairs.py
"""Negative control for the share contrasts and the signal-to-noise diagnostic: same-genotype pairs within a date.

For every assay, every ordered pair (A, B) of libraries with the same genotype label and the same date is treated
as a pseudo 'mutant / control' pair, and the same quantities as other_assays are computed (raw log2 share ratio,
R_quiet, adj = log2(R_c / R_quiet) for classes with A's enrichment >= 1.5). Only one orientation per unordered pair
is reported for raw values (the other is the negative); adj is reported for both orientations because it is not
antisymmetric. Compared with the genotype pairs, this shows how large these quantities get without a genotype
difference. For RING1B, the two 'mutant' libraries without a detectable Bap1 deletion (settle_ctrl3: Ring1Bmut1,
Ring1Bmut2) are also treated as same-genotype with the controls of their date.
Input: results/recount_cells.tsv and results/recount_territory.tsv (this folder).
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2")
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = ["none", "up", "down", "invariant"]
KEYS = ["me3_only", "active", "bivalent", "ov_up", "ov_down", "hox", "me3_only__up", "bivalent__down", "quiet"]


def main():
    C = pd.read_csv(HERE / "results/recount_cells.tsv", sep="\t", dtype={"pair": str, "date": str})
    T = pd.read_csv(HERE / "results/recount_territory.tsv", sep="\t")
    rb = T.readable_bins.iloc[0]
    tb = {f"{r['class']}__{r.overlay}": r.bins for _, r in T.iterrows()}
    t = {k: tb[k] / rb for k in tb}
    for c in CLS7:
        t[c] = sum(t[f"{c}__{o}"] for o in OV)
    t["quiet"] = t["quiet_inter"] + t["quiet_genic"]
    for o in OV[1:]:
        t[f"ov_{o}"] = sum(tb[f"{c}__{o}"] for c in CLS7 + ["unreadable"]) / rb
    t["hox"] = T.hox_readable_bins.iloc[0] / rb
    tot = sum(C[f"n_{c}__{o}"] for c in CLS7 for o in OV)
    S = pd.DataFrame({f"{c}__{o}": C[f"n_{c}__{o}"] / tot for c in CLS7 for o in OV})
    for c in CLS7:
        S[c] = sum(S[f"{c}__{o}"] for o in OV)
    S["quiet"] = S.quiet_inter + S.quiet_genic
    for o in OV[1:]:
        S[f"ov_{o}"] = sum(C[f"n_{c}__{o}"] for c in CLS7 + ["unreadable"]) / tot
    S["hox"] = C.n_hox / tot
    S = pd.concat([C[["assay", "sample", "genotype", "date", "pair"]], S], axis=1)
    # RING1B: deletion-based genotype from settle_ctrl3
    S["geno_eff"] = S.genotype
    S.loc[S["sample"].isin(["Ring1Bmut1", "Ring1Bmut2"]), "geno_eff"] = "undeleted_mut"
    rows = []
    for (a, d), g in S.groupby(["assay", "date"]):
        recs = g.to_dict("records")
        for x, y in itertools.permutations(recs, 2):
            if x["sample"] == y["sample"]:
                continue
            kind = None
            if x["genotype"] == y["genotype"]:
                kind = f"same label ({x['genotype']})"
            if a == "RING1B_adult" and x["geno_eff"] == "undeleted_mut" and y["genotype"] == "ctrl":
                kind = "undeleted mut vs ctrl"
            if a == "RING1B_adult" and x["genotype"] == "mut" and x["geno_eff"] == "mut" and y["genotype"] == "ctrl":
                kind = "deleted mut vs ctrl"
            if kind is None:
                continue
            Rq = (x["quiet"] - t["quiet"]) / (y["quiet"] - t["quiet"])
            r = dict(assay=a, date=d, kind=kind, A=x["sample"], B=y["sample"], R_quiet=Rq)
            for k in KEYS:
                r[f"raw::{k}"] = np.log2(x[k] / y[k])
                e = y[k] / t[k]
                R = (x[k] - t[k]) / (y[k] - t[k])
                r[f"adj::{k}"] = np.log2(R / Rq) if (e >= 1.5 and R > 0 and Rq > 0 and k != "quiet") else np.nan
            rows.append(r)
    D = pd.DataFrame(rows)
    D.to_csv(HERE / "results/null_pairs.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 260)
    show = ["R_quiet", "raw::me3_only", "raw::quiet", "adj::ov_up", "adj::ov_down", "adj::hox", "adj::me3_only",
            "adj::bivalent__down", "adj::me3_only__up"]
    for a, g in D.groupby("assay"):
        print(f"\n=== {a}")
        print(g[["date", "kind", "A", "B"] + show].round(3).to_string(index=False))
    # Summary: mean |value| by kind
    summ = D.groupby(["assay", "kind"])[show].agg(lambda v: np.nanmean(np.abs(v))).round(3)
    summ.to_csv(HERE / "results/null_pairs_abs_summary.tsv", sep="\t")
    print("\nmean absolute value by comparison kind\n", summ.to_string())


if __name__ == "__main__":
    main()
