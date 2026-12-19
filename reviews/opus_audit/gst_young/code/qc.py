# research/reviews/opus_audit/gst_young/code/qc.py
"""Library QC for the 30 GST libraries and conversion of count matrices for R.

1. Fraction of q15 autosomal fragments inside each region set (FRiP-like), duplicate rate.
2. Bap1 floxed-core retention (settle_ctrl3 method): odds core/flank of each library divided by the
   pooled odds of all other control GST libraries (leave-one-out), exact Clopper-Pearson interval
   with the reference treated as fixed. Also within-stage reference as a sensitivity.
3. Writes counts_<set>_<filter>.tsv.gz next to the parquets (R_env has no arrow).
Outputs: results/library_qc.tsv, results/bap1_retention.tsv
"""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import beta

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")


def cp(k, n, a=0.05):
    lo = beta.ppf(a / 2, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(1 - a / 2, k + 1, n - k) if k < n else 1.0
    return lo, hi


def main():
    lib = pd.read_csv(RES / "library_table.tsv", sep="\t", dtype={"batch": str})
    for s in ("adult", "p13", "p12", "union"):
        for f in ("q15", "q30u"):
            M = pd.read_parquet(SCR / f"counts_{s}_{f}.parquet")
            M.to_csv(SCR / f"counts_{s}_{f}.tsv.gz", sep="\t", index=False)
            if f == "q15":
                tot = M.drop(columns="rid").sum()
                lib[f"frac_in_{s}"] = lib.track.map(tot) / lib.aut_frag_q15
    dup = []
    for r in lib.itertuples():
        with h5py.File(r.h5, "r") as h:
            dup.append(1 - h.attrs["unique_fragments"] / (h.attrs["proper_autosomal"] / 2))
    lib["dup_rate"] = dup
    lib.to_csv(RES / "library_qc.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(lib[["track", "stage", "genotype", "batch", "aut_frag_q15", "dup_rate", "frac_in_adult", "frac_in_p13",
               "frac_in_p12", "frac_in_union"]].to_string())

    c = pd.read_csv(RES / "bap1_core.tsv", sep="\t", dtype={"batch": str})
    rows = []
    for ref_rule in ("all_gst_controls", "same_stage_controls"):
        for i, r in c.iterrows():
            ref = c[(c.genotype == "ctrl") & (c.index != i)]
            if ref_rule == "same_stage_controls":
                st = "young" if r.stage in ("P12", "P13") else "adult"
                ref = ref[ref.stage.isin(["P12", "P13"]) if st == "young" else ref.stage == "adult"]
            o_ref = ref.core.sum() / ref.flank.sum()
            k, m = int(r.core), int(r.core + r.flank)
            lo, hi = cp(k, m)
            rows.append(dict(reference=ref_rule, track=r.track, stage=r.stage, genotype=r.genotype, batch=r.batch,
                             core=k, flank=int(r.flank), ref_core=int(ref.core.sum()), ref_flank=int(ref.flank.sum()),
                             retention=(k / r.flank) / o_ref, ret_lo=(lo / (1 - lo)) / o_ref,
                             ret_hi=(hi / (1 - hi)) / o_ref if hi < 1 else np.inf))
    R = pd.DataFrame(rows)
    R.to_csv(RES / "bap1_retention.tsv", sep="\t", index=False)
    print(R[R.reference == "all_gst_controls"].to_string())
    for g, x in R[R.reference == "all_gst_controls"].groupby(["stage", "genotype"]):
        print("pooled", g, "core", x.core.sum(), "flank", x.flank.sum())


if __name__ == "__main__":
    main()
