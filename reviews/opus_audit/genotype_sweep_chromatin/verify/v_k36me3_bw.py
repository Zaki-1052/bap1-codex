# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_k36me3_bw.py
# H3K36me3 260221 bigwig core/flank-B signal ratio relative to the other controls (run inline at 20:36 UTC; saved verbatim).
import pyBigWig, numpy as np, time, glob
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
W={"core":[(31254032,31256791)],"B":[(31243400,31249000),(31257400,31267400)]}
r={}
for p in sorted(glob.glob("/media/rs_256/normalization/sorted_260221_index_*_H3K36me3_*_norm.bw")):
    i=int(p.split("index_")[1].split("_")[0]); lab=p.split("Math1_")[1].split("_H3K36")[0]
    bw=pyBigWig.open(p)
    s={k:sum(np.nansum(np.array(bw.values("chr14",a,b),float)) for a,b in v) for k,v in W.items()}
    r[(i,lab)]=s
ctrl=[k for k in r if k[1].startswith("ctrl")]
for k,s in sorted(r.items()):
    ref=[c for c in ctrl if c!=k]
    pc=sum(r[c]["core"] for c in ref)/sum(r[c]["B"] for c in ref)
    print(k[0],k[1],"core/flankB signal",round(s["core"]/s["B"],4),"retention vs other ctrls",round((s["core"]/s["B"])/pc,3))
