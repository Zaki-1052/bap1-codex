# research/reviews/opus_audit/rederive_offsets_background/code/check_alignment.py
"""Diagnostic: are all bigWig intervals of the plotted tracks on the 50 bp grid, across whole
chromosomes? If not, assigning interval values to bins (last-writer) differs from the per-base
mean per bin. Reports, per track, the number of intervals whose start or end (other than the
chromosome end) is off-grid, and the summed signal (value x bp / 50) they carry."""
import sys, time
import numpy as np, pyBigWig
ROOT = "/data/rs_256/genomewide_plots"
tracks = sys.argv[1:]
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
for t in tracks:
    bw = pyBigWig.open(f"{ROOT}/{t}"); ch = bw.chroms()
    off = 0; n = 0; offsig = 0.0; totsig = 0.0
    for c in [f"chr{i}" for i in range(1, 20)]:
        a = np.array(bw.intervals(c), dtype=np.float64)
        s, e, v = a[:, 0], a[:, 1], a[:, 2]
        bad = ((s % 50) != 0) | (((e % 50) != 0) & (e != ch[c]))
        n += s.size; off += int(bad.sum())
        offsig += float((v[bad] * (e[bad] - s[bad])).sum() / 50); totsig += float((v * (e - s)).sum() / 50)
    print(f"{t}\tintervals {n}\toff-grid {off}\toff-grid signal fraction {offsig/totsig:.6f}", flush=True)
