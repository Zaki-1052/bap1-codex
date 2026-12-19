# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_bw_tss.py
"""Fraction of chr11 bigwig signal within 1 kb of a GENCODE vM25 transcript TSS, for the lab's
early H2A.Zac/H2A.Zub genotype bigwigs that Astra used (chromatin_tracks.tsv early_zac/zub).
Usage: python v_bw_tss.py GTF name=path ..."""
import gzip, sys, time
import numpy as np, pyBigWig
gtf = sys.argv[1]
tss = set()
with gzip.open(gtf, "rt") as f:
    for line in f:
        if line.startswith("chr11\t"):
            x = line.split("\t")
            if x[2] == "transcript":
                tss.add(int(x[3]) - 1 if x[6] == "+" else int(x[4]) - 1)
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), len(tss), "chr11 TSS")
for arg in sys.argv[2:]:
    n, p = arg.split("=", 1)
    bw = pyBigWig.open(p)
    L = bw.chroms("chr11")
    v = np.nan_to_num(np.array(bw.values("chr11", 0, L), dtype=np.float64))
    mask = np.zeros(L, bool)
    for t in tss:
        mask[max(0, t - 1000):t + 1001] = True
    print(n, round(float(v[mask].sum() / v.sum()), 4), flush=True)
