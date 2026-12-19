# research/reviews/opus_audit/genotype_sweep_chromatin/calibrate.py
"""Calibrate bigwig units against BAM fragment counts on libraries that have both.

For each validation pair: k_raw = bigwig units over core+Ldist+prom+R / BAM raw fragments in the
same windows; k_col = the same over collapsed fragments. Also compares the core/flankB ratio
from the two sources. Output: calibration.tsv and a printed summary used to choose the
conversion factor for bigwig-only libraries.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

OUT = Path(__file__).resolve().parent


def bam_name(bw_lib):
    if bw_lib.startswith("GST-MeCP2_"):
        return bw_lib.replace("GST-MeCP2_", "GST_")
    if bw_lib.startswith("RING1B_"):
        return bw_lib.replace("_adult_", "_")
    return bw_lib


def main():
    bw = pd.read_csv(OUT / "bigwig_counts.tsv", sep="\t")
    bw = bw[bw.role == "validation"].copy()
    bam = pd.read_csv(OUT / "bam_counts.tsv", sep="\t").set_index("library")
    bw["bam_library"] = bw.library.map(bam_name)
    miss = set(bw.bam_library) - set(bam.index)
    if miss:
        raise SystemExit(f"validation bigwigs without BAM match: {sorted(miss)}")
    w = ["core", "Ldist", "prom", "R"]
    rows = []
    for r in bw.itertuples():
        b = bam.loc[r.bam_library]
        units = sum(getattr(r, f"bw_{x}") for x in w)
        raw = sum(b[f"frag_{x}"] for x in w)
        col = sum(b[f"col_{x}"] for x in w)
        rows.append({"library": r.library, "bam_library": r.bam_library, "mark": r.library.split("_")[0],
                     "bw_units": units, "bam_raw": raw, "bam_col": col, "k_raw": units / raw, "k_col": units / col,
                     "bw_core_flankB": r.bw_core / (r.bw_Ldist + r.bw_R),
                     "bam_core_flankB": b.frag_core / (b.frag_Ldist + b.frag_R),
                     "bw_core_flankA": r.bw_core / (r.bw_Ldist + r.bw_prom + r.bw_R),
                     "bam_core_flankA": b.frag_core / (b.frag_Ldist + b.frag_prom + b.frag_R)})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "calibration.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 200)
    print(df.groupby("mark")[["k_raw", "k_col"]].describe().round(3).to_string())
    print("overall k_raw median", round(df.k_raw.median(), 3), "IQR", df.k_raw.quantile([.25, .75]).round(3).tolist())
    for f in ["flankB", "flankA"]:
        rho = spearmanr(df[f"bw_core_{f}"], df[f"bam_core_{f}"]).statistic
        lr = np.log2(df[f"bw_core_{f}"] / df[f"bam_core_{f}"]).replace([np.inf, -np.inf], np.nan)
        print(f"core/{f}: Spearman bigwig vs BAM {rho:.3f}; log2(bw/bam) median {lr.median():.3f}, "
              f"IQR {lr.quantile(.25):.3f} to {lr.quantile(.75):.3f}")


if __name__ == "__main__":
    main()
