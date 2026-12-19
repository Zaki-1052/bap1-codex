# /data2/codex/research/reviews/opus_audit/provenance/code/igg_bap1.py
# Bap1 floxed-interval coverage in the two IgG bigWigs (raw 50 bp bin counts). Ratio =
# (signal per bp in chr14:31,254,032-31,256,791) / (signal per bp in the flanking Bap1 gene parts).
# Approximate fragment counts = signal sum / (50 * mean bins per fragment) are NOT computed because
# bamCoverage settings are unknown; the signal sums are reported as is. Read-only.
import pyBigWig, numpy as np, datetime
D=(31254032,31256791); L=(31251449,31253575); R=(31257288,31259944)
def ssum(bw,c,s,e):
    ivs=bw.intervals(c,s,e)
    if not ivs: return 0.0
    a=np.array(ivs,float); return float(((np.minimum(a[:,1],e)-np.maximum(a[:,0],s))*a[:,2]).sum())
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
for p in ["/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw","/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw"]:
    bw=pyBigWig.open(p); d=ssum(bw,"chr14",*D); f=ssum(bw,"chr14",*L)+ssum(bw,"chr14",*R)
    print(p.split('/')[-1], "deleted_sum", d, "flank_sum", f, "ratio", round((d/2759)/(f/4782),3) if f>0 else "NA")
