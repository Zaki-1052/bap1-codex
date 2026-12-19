# /data2/codex/research/reviews/opus_audit/provenance/code/transgene_screen.py
# Math1-Cre transgene footprint screen across bigWig tracks. The Math1-Cre transgene carries Atoh1
# (Math1) enhancer sequence, so carriers show extra signal at the endogenous Atoh1 3' region
# (lab artifact list: chr6:64725000-64735000). Footprint = mean density over chr6:64,733,500-64,735,000
# (the 1.5 kb peak seen in every Cre-carrying ATAC library) divided by mean density over a local
# 2 Mb background (chr6:63.73-65.73 Mb) excluding chr6:64,715,000-64,745,000. Compare within a mark only.
# Read-only.
import sys, pyBigWig, numpy as np, datetime
C="chr6"; FS, FE = 64733500, 64735000; BS, BE = 63733500, 65735000; XS, XE = 64715000, 64745000
def ssum(bw, s, e):
    ivs = bw.intervals(C, s, e)
    if not ivs: return 0.0
    a = np.array(ivs, dtype=float)
    return float(((np.minimum(a[:,1], e) - np.maximum(a[:,0], s)) * a[:,2]).sum())
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
print("track\tfootprint_density\tlocal_background_density\tfootprint_ratio")
for p in sys.argv[1:]:
    bw = pyBigWig.open(p)
    f = ssum(bw, FS, FE) / (FE - FS)
    bg = (ssum(bw, BS, XS) + ssum(bw, XE, BE)) / ((XS - BS) + (BE - XE))
    print(f"{p}\t{f:.4g}\t{bg:.4g}\t{f/bg if bg>0 else float('nan'):.2f}")
    bw.close()
