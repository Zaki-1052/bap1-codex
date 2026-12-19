# research/reviews/opus_audit/offset_marks/verify/code/nruns.py
"""N runs (hard-masked bases, N or n) per autosome of the lab Bowtie 2 reference FASTA.
Independent readable definition for the verification: readable = non-N base (base level, not 50 bp bins).
Output: scratch npz with starts/ends (0-based half-open) per chromosome and chromosome lengths."""
import sys
import numpy as np, pysam
FA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
OUT = sys.argv[1]
fa = pysam.FastaFile(FA)
d = {}
for c in [f"chr{i}" for i in range(1, 20)] + ["chrX"]:
    s = np.frombuffer(fa.fetch(c).encode(), dtype=np.uint8)
    isn = (s == ord("N")) | (s == ord("n"))
    x = np.diff(np.r_[0, isn.view(np.int8), 0])
    st, en = np.flatnonzero(x == 1), np.flatnonzero(x == -1)
    d[f"s_{c}"], d[f"e_{c}"], d[f"len_{c}"] = st.astype(np.int64), en.astype(np.int64), np.int64(s.size)
    print(c, s.size, "N bases", int(isn.sum()), "runs", st.size, flush=True)
np.savez(OUT, **d)
