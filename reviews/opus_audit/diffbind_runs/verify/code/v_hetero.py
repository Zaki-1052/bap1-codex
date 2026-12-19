# research/reviews/opus_audit/diffbind_runs/verify/code/v_hetero.py
# DR3 check: share of tested H2AK119ub regions that lose H2Aub within control
# H3K27me3 consensus (Epi/K27me3_ctrl.bed), for full-peak and 401 bp versions.
import sys, pandas as pd, numpy as np, bioframe as bf
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/diffbind_runs/verify/code")
from v_counts import load, tables
EPI="/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/"
me3 = pd.read_csv(EPI+"K27me3_ctrl.bed", sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"])
ac = pd.read_csv(EPI+"K27ac_ctrl.bed", sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"])
print("K27me3_ctrl intervals", len(me3), "bp", int((me3.end-me3.start).sum()))
res=[]
for k in ["adult_ub_full","adult_ub_401_v2","adult_ub_401_v3","adult_ub_401_original"]:
    d,_ = load(tables[k]); d = d.rename(columns={"chr":"chrom"})
    d["start"]=d.start.clip(lower=0)
    d["down"] = (d.FDR<0.05)&(d.Fold<0); d["up"]=(d.FDR<0.05)&(d.Fold>0)
    d["in_me3"] = bf.count_overlaps(d[["chrom","start","end"]], me3)["count"].values>0
    d["in_ac"] = bf.count_overlaps(d[["chrom","start","end"]], ac)["count"].values>0
    n_me3 = int(d.in_me3.sum()); dn_me3 = int((d.in_me3 & d.down).sum())
    n_me3_noac = int((d.in_me3 & ~d.in_ac).sum()); dn_me3_noac=int((d.in_me3 & ~d.in_ac & d.down).sum())
    res.append(dict(table=k, regions=len(d), down=int(d.down.sum()),
        regions_in_me3=n_me3, down_in_me3=dn_me3, pct_me3_regions_down=round(100*dn_me3/n_me3,2),
        pct_downs_in_me3=round(100*dn_me3/d.down.sum(),2),
        regions_me3_not_ac=n_me3_noac, down_me3_not_ac=dn_me3_noac, pct_me3_not_ac_down=round(100*dn_me3_noac/n_me3_noac,2),
        up_in_me3=int((d.in_me3&d.up).sum())))
out=pd.DataFrame(res); pd.set_option("display.width",250); print(out.to_string(index=False)); out.to_csv(sys.argv[1],sep="\t",index=False)
