# research/reviews/opus_audit/gst_young/verify/code/frag_len.py
"""Mean fragment length per GST library (read-1 of proper pairs, MAPQ >= 15, |TLEN|), from 100 random 200 kb
autosomal windows per library (indexed queries; seed 20261219). Used for the effective-capture-width sensitivity
of the background-corrected bound: a fragment overlaps a region if it starts within (region + fragment length)."""
import glob
from pathlib import Path
import numpy as np, pandas as pd, pysam
RES = Path(__file__).resolve().parents[1] / "results"
rng = np.random.default_rng(20261219)
fa = pysam.FastaFile("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
AUT = [f"chr{i}" for i in range(1, 20)]
wins = [(c, int(s)) for c in rng.choice(AUT, 100) for s in [rng.integers(5_000_000, fa.get_reference_length(c) - 5_000_000)]]
rows = []
for b in sorted(glob.glob("/data2/rs_256/workdir/aligned.aug10/sorted/2*_Bap1_Math1_*_GST-MeCP2_*_aligned_reads.bam")):
    bam = pysam.AlignmentFile(b); t = []
    for c, s in wins:
        for r in bam.fetch(c, s, s + 200_000):
            if r.is_read1 and r.is_proper_pair and not r.is_secondary and not r.is_supplementary and r.mapping_quality >= 15:
                t.append(abs(r.template_length))
    t = np.array(t)
    rows.append(dict(bam=Path(b).name, n=len(t), mean_frag=float(t.mean()), median_frag=float(np.median(t))))
D = pd.DataFrame(rows); print(D.to_string()); D.to_csv(RES / "fragment_lengths.tsv", sep="\t", index=False)
