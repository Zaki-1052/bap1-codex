# research/reviews/opus_audit/gst_scale/verify/code/v_bigwig.py
"""Independent bigWig checks for finding GS1 (does not use the auditor's 50 bp caches or code).
One track per invocation (multiprocessing.Pool cannot create semaphores in this sandbox; first attempt failed,
logs/v_bigwig_attempt1_failed.log). Run via xargs -P.

Usage: v_bigwig.py <name> <bigwig>
  - autosomal total: sum over chr1-19 of pyBigWig exact 'sum' (whole chromosomes, no readable-bin filter)
  - gene-body mean: exact sum over each gene interval / interval length (uncovered bases count as 0, as in
    section 65e's coverage(weight=score) + viewMeans)
  - nf sample (for _norm_rnorm tracks only, given the matching _norm track path as 3rd arg): ratio norm/rnorm at
    up to 200,000 chr1 intervals with rnorm >= 1 (rnorm = round(norm / nf, 2) in the lab script)
Writes scratch bw_<name>.npy (gene means, order of genes.bed) and bwtot_<name>.tsv.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig

SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
AUT = [f"chr{i}" for i in range(1, 20)]
name, path = sys.argv[1], sys.argv[2]
genes = pd.read_csv(SCR / "genes.bed", sep="\t", header=None, names=["chr", "start", "end", "gene", "meth"])
bw = pyBigWig.open(path)
ch = bw.chroms()
tot = 0.0
for c in AUT:
    s = bw.stats(c, 0, ch[c], type="sum", exact=True)[0]
    tot += 0.0 if s is None else s
gb = np.empty(len(genes))
for i, r in enumerate(genes.itertuples(index=False)):
    e = min(int(r.end), ch[r.chr])
    s = bw.stats(r.chr, int(r.start), e, type="sum", exact=True)[0]
    gb[i] = (0.0 if s is None else s) / (e - int(r.start))
np.save(SCR / f"bw_{name}.npy", gb)
nf = np.nan
if len(sys.argv) > 3:
    nb = pyBigWig.open(sys.argv[3])
    iv = bw.intervals("chr1")
    rat = []
    for (s, e, v) in iv:
        if v >= 1:
            w = nb.stats("chr1", s, e, type="mean", exact=True)[0]
            if w is not None:
                rat.append(w / v)
        if len(rat) >= 200000:
            break
    nf = float(np.median(rat))
    nb.close()
bw.close()
with open(SCR / f"bwtot_{name}.tsv", "w") as f:
    f.write(f"{name}\t{tot}\t{nf}\n")
print(name, "aut_total", tot, "nf", nf, flush=True)
