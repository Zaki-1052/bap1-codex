# research/reviews/opus_audit/offset_marks/code/average_grid.py
"""Are the sdsc H3K36me3 and MeCP2 Ctrl/Mut proxies (on neither the 0.01 grid nor an RPKM integer grid)
averages of k 2-decimal tracks? A mean of k values on the 0.01 grid lies on the 0.01/k grid. Report, for
k = 1..12, the fraction of chr19 non-zero values within 1e-4 of the 0.01/k grid."""
import sys
import numpy as np, pyBigWig
for p in sys.argv[1:]:
    v = np.asarray(pyBigWig.open(p).intervals("chr19"), dtype=np.float64)[:, 2]; v = v[v > 0]
    fr = {k: np.mean(np.abs(v * 100 * k - np.round(v * 100 * k)) < 1e-2) for k in range(1, 13)}
    print(p.split("/")[-1], " ".join(f"k{k}:{f:.3f}" for k, f in fr.items()))
