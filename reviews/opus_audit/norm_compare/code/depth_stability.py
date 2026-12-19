# research/reviews/opus_audit/norm_compare/code/depth_stability.py
"""Depth stability: adult H2AK119ub genotype offsets at full depth versus binomially thinned to the ESC
benchmark depth (about 1.45 M kept fragments per library; seeds 1-3; count_pass.py --downsample)."""
import pandas as pd

from config import UNIT

RES = UNIT / "results"


def main():
    full = pd.read_csv(RES / "genotype_offsets_by_unit.tsv", sep="\t", dtype={"unit": str})
    full = full[(full.system == "adult") & (full.mark == "H2AK119ub")]
    rows = [full.assign(depth="full", seed=0)]
    for s in [1, 2, 3]:
        d = pd.read_csv(RES / f"genotype_offsets_by_unit_ds1p45M_s{s}.tsv", sep="\t", dtype={"unit": str})
        rows.append(d.assign(depth="1.45M", seed=s))
    D = pd.concat(rows)
    D.to_csv(RES / "depth_stability_by_unit.tsv", sep="\t", index=False)
    per_seed = D.groupby(["method", "depth", "seed"]).S.agg(["mean", "std"]).reset_index()
    summ = per_seed.groupby(["method", "depth"]).agg(mean_S=("mean", "mean"), seed_range=("mean", lambda x: x.max() - x.min()),
                                                     date_sd=("std", "mean")).unstack("depth")
    summ.columns = [f"{a}_{b}" for a, b in summ.columns]
    summ["shift_at_low_depth"] = summ["mean_S_1.45M"] - summ["mean_S_full"]
    summ.to_csv(RES / "depth_stability_summary.tsv", sep="\t")
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string())


if __name__ == "__main__":
    main()
