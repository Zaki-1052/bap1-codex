# research/reviews/opus_audit/offset_marks/code/readable_bins.py
"""Count non-N bases per 50 bp bin in the laboratory's hard-masked mm10 FASTA (the Bowtie 2 reference).
Output: an npz with one uint8 array per chromosome (chr1-19, chrX): number of non-N bases (0-50) in
bin i = [50*i, 50*i+50). The last bin of a chromosome is partial; its count is over the bases present.
A bin is 'readable' downstream when >= 25 of its bases are non-N (the >=50% rule used by Opus)."""
import sys, time, numpy as np, pysam
FASTA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
OUT = sys.argv[1]
BIN = 50
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
fa = pysam.FastaFile(FASTA)
out = {}
t0 = time.time()
for c in CH:
    L = fa.get_reference_length(c)
    seq = np.frombuffer(fa.fetch(c).encode("ascii"), dtype=np.uint8)
    assert seq.size == L, (c, seq.size, L)
    nonN = ~((seq == ord("N")) | (seq == ord("n")))
    nb = (L + BIN - 1) // BIN
    pad = np.zeros(nb * BIN, dtype=bool); pad[:L] = nonN
    out[c] = pad.reshape(nb, BIN).sum(axis=1).astype(np.uint8)
    print(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {c} len={L} bins={nb} nonN_bases={int(nonN.sum())} readable_bins(>=25)={int((out[c]>=25).sum())}", flush=True)
np.savez_compressed(OUT, **out)
print("done", round(time.time() - t0, 1), "s")
