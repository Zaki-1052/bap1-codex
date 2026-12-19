# research/reviews/opus_audit/diffbind_runs/verify/code/v_hetero_chromhmm.py
# DR3 sensitivity: heterochromatic denominator defined by the lab's ChromHMM
# state 2 (facultative heterochromatin) BED instead of control H3K27me3 peaks.
import sys, pandas as pd, numpy as np, bioframe as bf
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/diffbind_runs/verify/code")
from v_counts import load, tables
fh = pd.read_csv("/data/rs_256/genomewide_plots/251230-Challana-EmissionState2-facultativeheterochromatin.bed", sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"])
fh = bf.merge(fh)[["chrom","start","end"]]
print("state2 merged intervals", len(fh), "bp", int((fh.end-fh.start).sum()))
res=[]
for k in ["adult_ub_full","adult_ub_401_v2","adult_ub_401_v3"]:
    d,_ = load(tables[k]); d=d.rename(columns={"chr":"chrom"}); d["start"]=d.start.clip(lower=0)
    down=(d.FDR<0.05)&(d.Fold<0)
    # require >=50% of region in state 2 (majority) and any-overlap, two definitions
    cov = bf.coverage(d[["chrom","start","end"]], fh)
    frac = cov["coverage"].values/(d.end-d.start).clip(lower=1).values
    for lab,mask in [("any_overlap", frac>0), ("majority", frac>=0.5)]:
        n=int(mask.sum()); dn=int((mask&down).sum())
        res.append(dict(table=k, definition=lab, regions_in_state2=n, down_in_state2=dn, pct=round(100*dn/n,2), pct_downs_in_state2=round(100*dn/down.sum(),2)))
out=pd.DataFrame(res); print(out.to_string(index=False)); out.to_csv(sys.argv[1],sep="\t",index=False)
