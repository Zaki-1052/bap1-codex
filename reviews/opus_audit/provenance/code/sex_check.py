# /data2/codex/research/reviews/opus_audit/provenance/code/sex_check.py
# Sex check from bigWig signal: signal in the single-copy short arm of chrY (mm10 chrY:0.5-3.0 Mb,
# Kdm5d/Eif2s3y/Uty/Ddx3y region) per million units of autosomal signal. Calibrated on adult H2AK119ub
# tracks whose donor sex is in the public metadata. Read-only.
import sys, pyBigWig, numpy as np, datetime
def ssum(bw, c, s, e):
    ivs = bw.intervals(c, s, e)
    if not ivs: return 0.0
    a = np.array(ivs, dtype=float)
    return float(((np.minimum(a[:,1], e) - np.maximum(a[:,0], s)) * a[:,2]).sum())
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
print("track\tchrY_0.5-3Mb_per_1e6_autosomal\tchrX_per_autosomal")
for p in sys.argv[1:]:
    bw = pyBigWig.open(p); ch = bw.chroms()
    auto = sum(ssum(bw, c, 0, ch[c]) for c in ch if c.replace('chr','').isdigit())
    y = ssum(bw, "chrY", 500_000, 3_000_000); x = ssum(bw, "chrX", 0, ch["chrX"])
    print(f"{p.split('/')[-1]}\t{1e6*y/auto:.2f}\t{x/auto:.4f}")
    bw.close()
