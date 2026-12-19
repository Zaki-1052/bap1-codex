# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v1b_summit_widths.py
# Width distribution of the summit-run DiffBind windows (executed inline at 21:05 UTC; log logs/v1b_summit_widths.log).
import pandas as pd
s0=pd.read_excel('/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx',sheet_name=0,usecols=['seqnames','start','end','width','FDR','Fold'])
print('width==401:',(s0.width==401).sum(),'of',len(s0)); print(s0.width.describe())
w=s0[s0.width!=401]; print('non-401 n',len(w),'sig',(w.FDR<0.05).sum()); print(w.head())
print('width==end-start+1', ((s0.end-s0.start+1)==s0.width).all())
