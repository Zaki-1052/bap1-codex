# /data2/codex/research/reviews/opus_audit/provenance/code/atoh1_profile.py
# Fine profile of bigWig signal around the Atoh1 locus (mm10 chr6:64.70-64.76 Mb), to test for the
# Math1-Cre transgene footprint (extra reads from the transgene's Atoh1-derived sequence).
# Reports, per track, density in 500 bp bins divided by density in the +-1 Mb flank (excluding the
# 10 kb lab blacklist window chr6:64725000-64735000). Read-only.
import sys, pyBigWig, numpy as np, datetime
C="chr6"; S=64725000; E=64735000
def ssum(bw, s, e):
    ivs = bw.intervals(C, s, e)
    if not ivs: return 0.0
    t=0.0
    for a,b,v in ivs:
        a2=max(a,s); b2=min(b,e)
        if b2>a2: t+=(b2-a2)*v
    return t
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
bins = list(range(64715000, 64745000, 500))
rows=[]
for p in sys.argv[1:]:
    bw = pyBigWig.open(p)
    fl = (ssum(bw, S-1_000_000, S) + ssum(bw, E, E+1_000_000))/2_000_000
    prof = [ssum(bw,b,b+500)/500/fl if fl>0 else float('nan') for b in bins]
    win = ssum(bw,S,E)/(E-S)/fl if fl>0 else float('nan')
    top = sorted(range(len(bins)), key=lambda i:-prof[i])[:4]
    print(f"{p.split('/')[-1]:55s} window/flank={win:7.2f}  max500bp/flank={max(prof):8.2f}  top_bins={[ (bins[i], round(prof[i],1)) for i in top]}")
    rows.append((p, prof))
    bw.close()
print("bin_start\t" + "\t".join(p.split('/')[-1] for p,_ in rows))
for i,b in enumerate(bins):
    print(str(b) + "\t" + "\t".join(f"{r[1][i]:.2f}" for r in rows))
