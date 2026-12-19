# research/reviews/opus_audit/upstream/code/atac_consensus_gap.py
"""Follow-up: Epi/ATAC_ctrl.bed reproduces exactly (+-1 bp) as a subset of the bp-covered-by->=2-of-5
control MACS2 calls, but 21,618 of the 58,711 such intervals are absent. Characterise which are absent
(chromosome, width, support, batch of supporting libraries) to identify the extra rule.
Output: results/atac_consensus_gap.tsv
"""
import sys
from pathlib import Path

import bioframe as bf
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus_provenance import D, EPI, OUT, read, rule_multi_k  # noqa: E402

LIBS = ["250310_ATAC_N702_N501_BAP1_MATH1_Ctr1_P100_S1_L006_aligned_reads_peaks.narrowPeak_subtracted.bed",
        "250310_ATAC_N703_N501_BAP1_MATH1_Ctr3_P100_S5_L006_aligned_reads_peaks.narrowPeak_subtracted.bed",
        "250731_ATAC__N701_N501_BAP1_MATH1_Ctr1_3037_S41_L007_aligned_reads_peaks.narrowPeak_subtracted.bed",
        "250731_ATAC__N701_N503_BAP1_MATH1_Ctr2_3093_S43_L007_aligned_reads_peaks.narrowPeak_subtracted.bed",
        "250731_ATAC__N702_N501_BAP1_MATH1_Ctr3_3374_S45_L007_aligned_reads_peaks.narrowPeak_subtracted.bed"]


def main():
    libs = [read(D / n) for n in LIBS]
    m2 = rule_multi_k(libs, 2)
    cons = read(EPI / "ATAC_ctrl.bed")
    o = bf.overlap(m2, cons, how="left", return_index=True, suffixes=("", "_c"))
    present = o.groupby("index").index_c.apply(lambda s: s.notna().any())
    m2["in_consensus"] = present.reindex(range(len(m2))).to_numpy()
    m2["width"] = m2.end - m2.start
    for i, (n, d) in enumerate(zip(LIBS, libs)):
        oo = bf.overlap(m2, d, how="left", return_index=True, suffixes=("", "_l"))
        m2[f"lib{i}"] = oo.groupby("index").index_l.apply(lambda s: s.notna().any()).reindex(range(len(m2))).to_numpy()
    m2["n_batch1"] = m2[["lib0", "lib1"]].sum(axis=1)
    m2["n_batch2"] = m2[["lib2", "lib3", "lib4"]].sum(axis=1)
    m2.to_csv(OUT / "atac_consensus_gap.tsv.gz", sep="\t", index=False)
    print("in consensus:", m2.in_consensus.value_counts().to_dict())
    print(pd.crosstab([m2.n_batch1, m2.n_batch2], m2.in_consensus))
    print(m2.groupby("in_consensus").width.describe().round(1))
    print(pd.crosstab(m2.chrom, m2.in_consensus).T.to_string())


if __name__ == "__main__":
    main()
