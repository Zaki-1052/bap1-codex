# research/reviews/opus_audit/genotype_sweep_chromatin/build_mini_index.py
"""Mini-reference for the 260812 FASTQ prefilter (run once at 19:21 UTC, Dec 19, 2026; recorded
here from the inline command): lab hard-masked mm10 chr14:31,233,400-31,277,400 (Bap1 +-~22 kb),
chrY:700,000-1,400,000 (sex) and P1 cre X03453.1. Then:
  bowtie2-build -q --threads 4 mini.fa mini   (mariner_env Bowtie 2 2.5.4)
The first prefilter attempt (fastq_kmers.py k-mers + grep -F) ran at ~10 MB/s (30 s per 2M reads)
and was abandoned for this Bowtie 2 --local prefilter (~190k pairs/s with 4 threads)."""
import sys
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/genotype_sweep_chromatin")
from fastq_kmers import fetch, CRE  # noqa: E402
S = "/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin/mini/"
with open(S + "mini.fa", "w") as fh:
    fh.write(">bap1_31233400\n" + fetch("chr14", 31233400, 31277400) + "\n")
    fh.write(">chrY_700000\n" + fetch("chrY", 700000, 1400000) + "\n")
    cre = "".join(l.strip() for l in open(CRE) if not l.startswith(">")).upper()
    fh.write(">cre\n" + cre + "\n")
