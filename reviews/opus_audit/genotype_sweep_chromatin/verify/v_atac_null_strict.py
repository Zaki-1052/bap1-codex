# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_atac_null_strict.py
# Count-matched null summaries for ATAC_mut1 at three thresholds (run inline at 20:30 UTC; saved here verbatim).
import numpy as np, pandas as pd, time
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), "inline strict-threshold null summary")
d = pd.read_csv("/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin_verify/atac_null.tsv", sep="\t")
w = d.pivot_table(index="locus", columns="library", values=["core","flankB"], aggfunc="sum")
ctr=[f"ATAC_ctrl{i}" for i in range(1,7)]; mts=[f"ATAC_mut{i}" for i in range(1,7)]
for minc, minf in [(120,500),(100,400),(60,250)]:
    k=(w["core"][ctr].sum(1)>=minc)&(w["flankB"][ctr].sum(1)>=minf); x=w[k]
    a,b=x["core"]["ATAC_mut1"]+.5,x["flankB"]["ATAC_mut1"]+.5
    c,e=x["core"][mts[1:]].sum(1)+.5,x["flankB"][mts[1:]].sum(1)+.5
    c2,e2=x["core"][ctr].sum(1)+.5,x["flankB"][ctr].sum(1)+.5
    l1=np.log2((a/b)/(c/e)); l2=np.log2((a/b)/(c2/e2))
    print(f"min ctrl core {minc}, flankB {minf}: n={k.sum()}; mut1 vs mut2-6: median OR {2**l1.median():.3f}, frac>=3.08 {np.mean(l1>=np.log2(3.08)):.4f} ({int((l1>=np.log2(3.08)).sum())}); mut1 vs ctrl: median {2**l2.median():.3f}, frac<=0.587 {np.mean(l2<=np.log2(0.587)):.4f} ({int((l2<=np.log2(0.587)).sum())})")
