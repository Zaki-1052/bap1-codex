# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v10_small.py
# 4K/4L BED widths; FRiP (featureCounts fragments / mapped pairs), chrM share and library-size offsets
# (executed inline at 21:32 UTC from the verify folder; log logs/v10_small.log; output results/v10_frip_offsets.tsv).
import pandas as pd, numpy as np
from scipy.stats import spearmanr
for f in ["/data/rs_256/genomewide_plots/ATAC_up.bed","/data/rs_256/genomewide_plots/ATAC_down.bed"]:
    b=pd.read_csv(f,sep="\t",header=None,usecols=[0,1,2]); w=b[2]-b[1]
    print(f, "rows",len(b),"BED width>400:",int((w>400).sum()),"max",int(w.max()))
idx=pd.read_csv("results/idxstats_mapped.tsv",sep="\t")
fr=pd.read_csv("results/fc_frags.txt.summary",sep="\t",index_col=0).loc["Assigned"].to_numpy()
off=pd.read_csv("results/v6_library_offsets.tsv",sep="\t")
d=pd.DataFrame({"library":idx.library,"frip_frags_over_mapped_pairs":np.round(fr/(idx.mapped/2),4),
                "chrM_share_mapped":np.round(idx.chrM_mapped/idx.mapped,4),"offset_libsize":off.offset_libsize})
print(d.to_string(index=False))
print("Spearman(offset, FRiP) =", round(spearmanr(d.offset_libsize,d.frip_frags_over_mapped_pairs)[0],3),
      " Spearman(offset, chrM) =", round(spearmanr(d.offset_libsize,d.chrM_share_mapped)[0],3))
d.to_csv("results/v10_frip_offsets.tsv",sep="\t",index=False)
