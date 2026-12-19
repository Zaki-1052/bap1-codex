# research/reviews/opus_audit/code_delegates_2/code/ring1b_pooled_controls.py
"""RING1B 260810: score each mutant against all three same-date controls, so that the comparison of the two
mutants without a detectable Bap1 deletion (Ring1Bmut1, Ring1Bmut2; settle_ctrl3) with the deleted Ring1Bmut3
does not depend on index-adjacent pairing.

adj (signal-to-noise scaled, territory background, pooled-quiet anchor) separates into per-library terms, so the
mean of adj over the three controls equals the adj against their geometric pooling. Also reports raw enrichment
over territory (share / territory share) per library for ub-up, Hox, ub-down and quiet, which needs no scaling model.
Inputs: results/null_pairs.tsv, results/recount_cells.tsv, results/recount_territory.tsv (this folder).
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2")
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = ["none", "up", "down", "invariant"]


def main():
    N = pd.read_csv(HERE / "results/null_pairs.tsv", sep="\t")
    N = N[(N.assay == "RING1B_adult") & (N.date.astype(str) == "260810") & N.B.str.contains("ctrl")
          & N.A.str.contains("mut")]
    cols = ["adj::ov_up", "adj::me3_only__up", "adj::hox", "adj::ov_down", "adj::bivalent__down", "adj::me3_only",
            "R_quiet", "raw::me3_only", "raw::quiet"]
    M = N.groupby("A")[cols].agg(["mean", "min", "max"]).round(3)
    M.columns = [f"{a}|{b}" for a, b in M.columns]
    M.to_csv(HERE / "results/ring1b_pooled_controls.tsv", sep="\t")
    pd.set_option("display.width", 250)
    print("Each 260810 mutant scored against ctrl1, ctrl2, ctrl3 (mean, min, max over the three):")
    print(M.T.to_string())
    # Raw enrichment over territory per library, no scaling model
    C = pd.read_csv(HERE / "results/recount_cells.tsv", sep="\t", dtype={"date": str})
    C = C[C.assay == "RING1B_adult"]
    T = pd.read_csv(HERE / "results/recount_territory.tsv", sep="\t")
    rb = T.readable_bins.iloc[0]
    tb = {f"{r['class']}__{r.overlay}": r.bins for _, r in T.iterrows()}
    tot = sum(C[f"n_{c}__{o}"] for c in CLS7 for o in OV)
    t_up = sum(tb[f"{c}__up"] for c in CLS7 + ["unreadable"]) / rb
    t_down = sum(tb[f"{c}__down"] for c in CLS7 + ["unreadable"]) / rb
    t_q = sum(tb[f"{c}__{o}"] for c in ["quiet_inter", "quiet_genic"] for o in OV) / rb
    t_hox = T.hox_readable_bins.iloc[0] / rb
    E = pd.DataFrame({"sample": C["sample"], "date": C.date,
                      "e_ub_up": sum(C[f"n_{c}__up"] for c in CLS7 + ["unreadable"]) / tot / t_up,
                      "e_ub_down": sum(C[f"n_{c}__down"] for c in CLS7 + ["unreadable"]) / tot / t_down,
                      "e_hox": C.n_hox / tot / t_hox,
                      "e_quiet": sum(C[f"n_{c}__{o}"] for c in ["quiet_inter", "quiet_genic"] for o in OV) / tot / t_q})
    E["e_ub_up_over_ub_down"] = E.e_ub_up / E.e_ub_down
    E.to_csv(HERE / "results/ring1b_raw_enrichment.tsv", sep="\t", index=False, float_format="%.4f")
    print("\nRaw enrichment over territory (no scaling model):")
    print(E.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
