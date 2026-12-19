# research/reviews/opus_audit/ring1b_propagation/code/bigwig_deletion.py
"""Bap1 floxed-core coverage from the lab's RING1B coverage bigWigs (/media/rs_256/normalization/*_norm.bw),
including a third adult RING1B experiment (prep 260522, index 41-44: ctrl_1, mut_1, ctrl_2, mut_2) whose BAMs
are not on EC2 and which no current analysis uses.

Coverage is summed over 50 bp bins (deepTools bamCoverage), so the core/flank ratio is a coverage ratio, not
a fragment count; a uniform track scaling cancels. Calibrate against the BAM-count ratios of the 260810/260430
libraries (settle_ctrl3/ring1b_bam_bap1_counts.tsv) before reading 260522.
Windows as in settle_ctrl3: core chr14:31,254,032-31,256,791 (0-based half-open), flanks 10 kb each side.
"""
import glob
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

OUT = Path(__file__).resolve().parents[1] / "results"
CORE = (31254032, 31256791)
FL = [(31243400, 31253400), (31257400, 31267400)]


def cov(bw, s, e):
    iv = bw.intervals("chr14", s, e) or []
    tot = 0.0
    for a, b, v in iv:
        tot += v * (min(b, e) - max(a, s))
    return tot


def main():
    rows = []
    for f in sorted(glob.glob("/media/rs_256/normalization/sorted_*RING1B*_norm.bw")):
        bw = pyBigWig.open(f)
        c = cov(bw, *CORE)
        fl = sum(cov(bw, *w) for w in FL)
        name = Path(f).name
        prep = name.split("_")[1]
        idx = name.split("_index_")[1].split("_")[0]
        gt = "mut" if "_mut" in name else "ctrl"
        rows.append({"file": name, "prep": prep, "index": int(idx), "genotype": gt, "core_cov": c, "flank_cov": fl,
                     "ratio": c / fl if fl else np.nan})
    d = pd.DataFrame(rows).sort_values(["prep", "index"])
    for prep, g in d.groupby("prep"):
        ref = g[g.genotype == "ctrl"].ratio.mean()
        d.loc[g.index, "ratio_rel_prep_ctrl_mean"] = g.ratio / ref
    d.to_csv(OUT / "bigwig_bap1_core_ratio.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 220)
    print(d.drop(columns="file").round(4).to_string(index=False))


if __name__ == "__main__":
    main()
