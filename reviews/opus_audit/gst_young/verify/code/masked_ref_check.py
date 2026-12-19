# research/reviews/opus_audit/gst_young/verify/code/masked_ref_check.py
"""Is the reference the GST BAMs were aligned to hard-masked? The BAM @PG lines name the Bowtie2 index
/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10, whose FASTA has ~1.11 Gb of autosomal N.
If reads were aligned to that masked index, essentially no aligned read-1 base should fall on an N in that FASTA.
Samples MAPQ>=15 read-1 alignments of proper pairs from fixed windows (indexed queries) in one P13 control and
one adult control BAM and reports the fraction whose reference span in the FASTA is mostly N.
Also reports the fraction of adult-region bases and lab-up bases that are N in that FASTA."""
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

FA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
BAMS = ["/data2/rs_256/workdir/aligned.aug10/sorted/260226_index_27_Bap1_Math1_P13_ctrl1_GST-MeCP2_S27_L003_aligned_reads.bam",
        "/data2/rs_256/workdir/aligned.aug10/sorted/250917_index_1_Bap1_Math1_adult_ctrl1_GST-MeCP2_S1_L005_aligned_reads.bam"]
fa = pysam.FastaFile(FA)
rng = np.random.default_rng(20261219)
AUT = [f"chr{i}" for i in range(1, 20)]
for b in BAMS:
    bam = pysam.AlignmentFile(b)
    n = nN = 0
    for c in AUT:
        L = fa.get_reference_length(c)
        for s in rng.integers(5_000_000, L - 5_000_000, 20):
            for r in bam.fetch(c, int(s), int(s) + 200_000):
                if r.is_read1 and r.is_proper_pair and not r.is_secondary and not r.is_supplementary and r.mapping_quality >= 15:
                    seq = fa.fetch(c, r.reference_start, r.reference_end)
                    n += 1
                    nN += seq.upper().count("N") > 0.5 * len(seq)
    print(Path(b).name[:40], "sampled read1", n, "mostly-N reference span", nN, f"{nN / max(n, 1):.5f}")
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young_verify")
M = pd.read_csv(SCR / "fc_adult_autosomal.tsv.gz", sep="\t")
for name, m in (("all adult regions", np.ones(len(M), bool)), ("lab_up", ((M.FDR < 0.05) & (M.Fold > 0)).values)):
    tot = nN = 0
    for c, s, e in M.loc[m, ["Chr", "Start", "End"]].itertuples(index=False):
        q = fa.fetch(c, s - 1, e).upper()
        tot += len(q); nN += q.count("N")
    print(name, "bases", tot, "N bases", nN, f"{nN / tot:.4f}")
