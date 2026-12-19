# research/reviews/opus_audit/atac_counts/code/small_checks.py
"""Small checks used in the README: autosomal lab counts, which rows separate the 4K/4L BEDs (7,620/3,744)
from the default_summits BEDs (7,585/3,724), and Cre-window calls in the summit run."""
import pandas as pd
F='/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt'
d=pd.read_csv(F,sep='\t'); a=d[d.Peak_Chr.str.match(r'^chr\d+$')]
s=a[a.FDR<.05]; print('lab fullpeak autosomal: N',len(a),'sig',len(s),'up',(s.Fold>0).sum(),'down',(s.Fold<0).sum())
print('lab fullpeak non-autosomal rows by contig:', d[~d.Peak_Chr.str.match(r'^chr\d+$')].Peak_Chr.value_counts().to_dict())
C='/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA/default_summits/'
cre=pd.read_csv('/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed',sep='\t',header=None)
for k in ('up','down'):
    g=pd.read_csv(f'/data/rs_256/genomewide_plots/ATAC_{k}.bed',sep='\t',header=None,usecols=[0,1,2])
    h=pd.read_csv(C+f'ATAC_{k}.bed',sep='\t',header=None,usecols=[0,1,2])
    gk=set(map(tuple,g.values)); hk=set(map(tuple,h.values)); extra=pd.DataFrame(sorted(gk-hk))
    incre=sum(any((r[0]==c[0]) and (r[2]>c[1]) and (r[1]<c[2]) for c in cre.itertuples(index=False)) for r in extra.itertuples(index=False))
    print(k,'4K/4L rows',len(gk),'default_summits rows',len(hk),'only in 4K/4L',len(extra),'of which in Cre windows',incre,'; only in default_summits',len(hk-gk))
    x=pd.read_excel('/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx',sheet_name='ATAC_all_annotated') if k=='up' else x
sx=x
for c in cre.itertuples(index=False):
    y=sx[(sx.seqnames==c[0])&(sx.end>c[1])&(sx.start<c[2])]
    print('summit run',c[3],'windows',len(y),'up',((y.FDR<.05)&(y.Fold>0)).sum(),'down',((y.FDR<.05)&(y.Fold<0)).sum())
