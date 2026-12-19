# research/reviews/opus_audit/settle_ctrl3/retention.py
"""Per-library retention of the floxed Bap1 core, with exact intervals.

Input: bap1_floxed_coverage.tsv (fragment midpoints, MAPQ>=30, from the parquets) and
ring1b_bam_bap1_counts.tsv (reads from the lab RING1B BAMs, -q 30, duplicates/secondary/
supplementary excluded; both mates counted, so counts are about twice the fragments).

For each library: odds_i = core/flank. Reference odds = pooled core/flank of the other
libraries of the same mark labelled control (leave-one-out for controls). Retention
rho = odds_i / odds_ref, i.e. the fraction of intact Bap1 core DNA relative to controls.
Exact 95% interval for rho from the conditional binomial of core among core+flank
(Clopper-Pearson), treating the reference as fixed (it has more counts; this understates
the width somewhat). Expected rho: intact 1; Bap1 fl/+ with Cre about 1 - r/2;
fl/fl with Cre about 1 - r, where r is the recombined fraction of alleles in the tissue,
estimated from the pooled mutant libraries of the H2AK119ub, H3K27ac and H3K27me1 sets.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

HERE = Path(__file__).resolve().parent


def cp(k, n, a=0.05):
    lo = beta.ppf(a / 2, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(1 - a / 2, k + 1, n - k) if k < n else 1.0
    return lo, hi


def odds(p):
    return p / (1 - p)


def table(df, mark_col, label):
    rows = []
    for mark, g in df.groupby(mark_col):
        for i, r in g.iterrows():
            ref = g[(g.genotype == "ctrl") & (g.index != i)]
            k0, n0 = ref.core.sum(), ref.flank.sum()
            if k0 == 0 or n0 == 0:
                continue
            o_ref = k0 / n0
            k, m = int(r.core), int(r.core + r.flank)
            lo, hi = cp(k, m)
            rows.append({"counts": label, "mark": mark, "library": r.library, "genotype": r.genotype,
                         "date": r.get("date", ""), "core": k, "flank": int(r.flank),
                         "ref_core": int(k0), "ref_flank": int(n0),
                         "retention": (k / r.flank) / o_ref if r.flank else np.nan,
                         "ret_lo": odds(lo) / o_ref, "ret_hi": odds(hi) / o_ref})
    return pd.DataFrame(rows)


def main():
    f = pd.read_csv(HERE / "bap1_floxed_coverage.tsv", sep="\t", dtype={"date": str})
    f["date"] = f["date"].fillna("")
    f["mark"] = f["library"].str.replace(r"(Early|Late)?(Ctrl|Mut|ctrl|mut)\d*$", "", regex=True)
    f.loc[f.library.str.startswith("RING1B"), "mark"] = "RING1B"
    f.loc[f.library.str.contains("Early"), "mark"] = f.loc[f.library.str.contains("Early"), "mark"] + "_P12"
    t1 = table(f, "mark", "parquet_fragments")

    # first line of the file is the run timestamp
    b = pd.read_csv(HERE / "ring1b_bam_bap1_counts.tsv", sep="\t", skiprows=1)
    b = b.rename(columns={"q30_core": "core", "q30_flank": "flank", "bam": "library"})
    b["genotype"] = np.where(b.library.str.contains("_mut_"), "mut", "ctrl")
    b["mark"] = "RING1B_bam_reads"
    t2 = table(b, "mark", "bam_reads")

    out = pd.concat([t1, t2], ignore_index=True)
    # recombined fraction r from pooled mutants of the well-counted marks
    for mk in ["H2AK119ub", "H3K27ac", "H3K27me1", "H2AK119ub_P12", "H3K27ac_P12"]:
        g = out[(out.mark == mk)]
        mu = g[g.genotype == "mut"]
        ctl = g[g.genotype == "ctrl"]
        o_mut = mu.core.sum() / mu.flank.sum()
        o_ctl = ctl.core.sum() / ctl.flank.sum()
        print(f"{mk}: pooled mutant retention {o_mut / o_ctl:.3f} (core {mu.core.sum()} / flank {mu.flank.sum()}; "
              f"controls {ctl.core.sum()} / {ctl.flank.sum()})")
    out.to_csv(HERE / "retention.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 220)
    print(out.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
