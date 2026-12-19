# research/reviews/opus_audit/settle_ctrl3/locus_scan.py
"""Scan the Bap1 locus in 500 bp windows for genomic depletion in each RING1B mutant library
relative to its same-run control, to test whether Ring1Bmut1/mut2 (260810 index 2 and 4) carry a
deletion of other Bap1 exons (a different floxed allele) rather than of exons 6-12.

Counts reads (MAPQ>=30, not unmapped/secondary/qcfail/duplicate/supplementary, both mates) per
window with pysam from the lab RING1B BAMs. Reference libraries: adult H2AK119ub fragment parquets
(public reads, MAPQ>=30 midpoints) pooled by genotype, to show where a recombined exon 6-12 allele
loses coverage. Window range chr14:31,236,000-31,276,000 (Bap1 exons span 31,251,450-31,259,944).
"""
from pathlib import Path
import glob
import numpy as np
import pandas as pd
import pysam
import pyarrow.parquet as pq

OUT = Path(__file__).resolve().parent / "locus_scan"
D = "/data2/rs_256/workdir/aligned.aug10/sorted"
START, END, W = 31236000, 31276000, 500
edges = np.arange(START, END + 1, W)
BAMS = {
    "c1": "sorted_260810_index_1_Bap1Math1_adult_ctrl_RING1B_S9_aligned_reads.bam",
    "m1": "sorted_260810_index_2_Bap1Math1_adult_mut_RING1B_S10_aligned_reads.bam",
    "c2": "sorted_260810_index_3_Bap1Math1_adult_ctrl_RING1B_S11_aligned_reads.bam",
    "m2": "sorted_260810_index_4_Bap1Math1_adult_mut_RING1B_S12_aligned_reads.bam",
    "c3": "sorted_260810_index_5_Bap1Math1_adult_ctrl_RING1B_S13_aligned_reads.bam",
    "m3": "sorted_260810_index_6_Bap1Math1_adult_mut_RING1B_S14_aligned_reads.bam",
    "c4": "sorted_260430_index_9_Bap1Math1_adult_ctrl_RING1B_S39_L002_aligned_reads.bam",
    "m4": "sorted_260430_index_10_Bap1Math1_adult_mut_RING1B_S40_L002_aligned_reads.bam",
}
counts = {}
for k, f in BAMS.items():
    c = np.zeros(len(edges) - 1, dtype=int)
    with pysam.AlignmentFile(f"{D}/{f}") as bam:
        for r in bam.fetch("chr14", START, END):
            if r.mapping_quality < 30 or r.flag & 3844:
                continue
            i = (r.reference_start - START) // W
            if 0 <= i < len(c):
                c[i] += 1
    counts[k] = c
meta = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
ub = meta[meta.public_name.str.startswith("H2AK119ubLate")]
for g in ["Ctrl", "Mut"]:
    c = np.zeros(len(edges) - 1, dtype=int)
    for srr in ub[ub.public_name.str.contains(g)].run_accession:
        t = pq.read_table(f"/data2/codex/work/retained/fragments/{srr}.parquet",
                          columns=["ch", "left", "span", "mapq"], filters=[("ch", "=", 14)]).to_pandas()
        t = t[t.mapq >= 30]
        mid = t.left.astype(np.int64) + t.span.astype(np.int64) // 2
        mid = mid[(mid >= START) & (mid < END)]
        c += np.bincount(((mid - START) // W).astype(int), minlength=len(edges) - 1)[: len(c)]
    counts[f"ub_{g.lower()}"] = c
df = pd.DataFrame(counts)
df.insert(0, "start", edges[:-1])
gtf = [(1, 31251450, 31251654), (2, 31251750, 31251779), (3, 31251900, 31251954), (4, 31252928, 31253060),
       (5, 31253456, 31253575), (6, 31254033, 31254094), (7, 31254167, 31254309), (8, 31254561, 31254639),
       (9, 31255086, 31255209), (10, 31255513, 31255660), (11, 31256111, 31256295), (12, 31256661, 31256791),
       (13, 31257289, 31257767), (14, 31257881, 31258041), (15, 31258284, 31258376), (16, 31258458, 31258530),
       (17, 31258706, 31259944)]
df["exons"] = [",".join(str(e) for e, s, t in gtf if s <= st + W and t >= st) for st in df.start]
OUT.mkdir(exist_ok=True)
df.to_csv(OUT / "bap1_locus_500bp.tsv", sep="\t", index=False)
# log2 ratio mutant/control per pair, normalised to the outer windows (outside 31,248,000-31,262,000)
outer = (df.start < 31248000) | (df.start >= 31262000)
rows = []
for m, c in [("m1", "c1"), ("m2", "c2"), ("m3", "c3"), ("m4", "c4"), ("ub_mut", "ub_ctrl")]:
    norm = df.loc[outer, m].sum() / df.loc[outer, c].sum()
    df[f"lr_{m}"] = np.log2((df[m] + 0.5) / (df[c] + 0.5) / norm)
pd.set_option("display.width", 220)
print(df[["start", "exons", "c1", "m1", "c2", "m2", "c3", "m3", "c4", "m4", "ub_ctrl", "ub_mut",
          "lr_m1", "lr_m2", "lr_m3", "lr_m4", "lr_ub_mut"]].round(2).to_string(index=False))
