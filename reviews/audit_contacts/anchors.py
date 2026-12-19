# reviews/audit_contacts/anchors.py
"""Audit the dimensions, repeated observations and peak overlap rule of the laboratory Fig 2D."""
from pathlib import Path
import os, sys, hashlib
import pandas as pd
import numpy as np
import bioframe as bf
from scipy import stats

lab=Path(os.environ.get('LAB_RS','/data2/rs_256'))
cool=lab/'hic/cool'
paper=cool/'paper/Figure2_active_cis_loops'
source=cool/'diffhic/diffhic_troubleshoot/results/diffhic_3x3_loops_adult_annotated.tsv'
workbook=cool/'cooltools/mark_saddle/diffbind_rep/fullpeak_diffbind/adult_H3K27ac_annotated.xlsx'
table=paper/'results/F2K_k27ac_contact_bins.csv'
cols=['chrom','start','end']
out=Path(sys.argv[1])
out.mkdir(exist_ok=False)
print(sys.version,pd.__version__,np.__version__,bf.__version__)
for f in [source,workbook,table,paper/'scripts/k27ac_contact_scatter.py',paper/'Figure2_plot.ipynb']:
    with f.open('rb') as h: print(hashlib.file_digest(h,'sha256').hexdigest(),f)

a=pd.read_table(source)
x=pd.read_csv(table)
assert a.loop_id.is_unique and len(a)==38053 and set(x.loop_id)<=set(a.loop_id)
ys=[]
for side in ['1','2']:
    part=a.loc[a['anchor'+side+'_H3K27ac'],['loop_id','chr'+side,'start'+side,'end'+side,'logFC','direction','significant']]
    part.columns=['loop_id',*cols,'logFC','direction','significant']
    ys.append(part)
historical=['loop_id',*cols,'logFC','direction','significant']
def ordered(d):
    return d[historical].sort_values(['loop_id',*cols]).reset_index(drop=True)
pd.testing.assert_frame_equal(ordered(pd.concat(ys)),ordered(x))
k=pd.read_excel(workbook,usecols=['seqnames','Peak_Start','Peak_End','start','end','Fold','FDR','Conc_ctrl','Conc_mut']).rename(columns={'seqnames':'chrom'})
assert (k.end-k.start==400).all()
print('source peak rows',len(k),'401 bp widths',sum(k.end-k.start==400),'full peak wider',sum(k.Peak_End-k.Peak_Start>400))
k=k.dropna().copy()
print('sign concordance',sum(np.sign(k.Fold)==np.sign(k.Conc_mut-k.Conc_ctrl)),'/',len(k))
print('panel rows',len(x),'from loops',x.loop_id.nunique(),'unique anchor coordinates',len(x[cols].drop_duplicates()))

def assign(s,e):
    reg=k[['chrom','Fold','FDR']].assign(start=s,end=e)
    ov=bf.overlap(x[cols],reg,how='inner',return_index=True)
    # Old code chooses the lowest FDR even when several peaks overlap.
    best=ov.loc[ov.groupby('index').FDR_.idxmin()].set_index('index')
    return best.Fold_.reindex(x.index)

x['as_staged']=assign(k.start,k.end)
x['summit_bed']=assign(k.start-1,k.end)
x['full_bed']=assign(k.Peak_Start-1,k.Peak_End)
np.testing.assert_allclose(x.as_staged,x.k27ac_fold,equal_nan=True)
def corr(d):
    return stats.spearmanr(d.x,d.logFC).statistic
rows=[]
for key in ['as_staged','summit_bed','full_bed']:
    d=x.loc[x[key].notna(),['loop_id',*cols,'logFC',key]].rename(columns={key:'x'})
    g=d.groupby(cols)
    assert g.x.nunique().max()==1
    units={'occurrence':d,'anchor':g[['logFC','x']].mean().reset_index(),
           'loop':d.groupby(['chrom','loop_id'])[['logFC','x']].mean().reset_index()}
    for unit,v in units.items():
        assert v.chrom.nunique()==19
        r=corr(v)
        drop=[corr(v[v.chrom!=c]) for c in v.chrom.unique()]
        rows.append(dict(peak_rule=key,unit=unit,n=len(v),rho=r,drop_chrom_min=min(drop),drop_chrom_max=max(drop)))
    print(key, 'eligible repeats',sum(g.size()>1),'max multiplicity',max(g.size()),'both ends',sum(d.loop_id.value_counts()==2))
    print('new',sum(x[key].notna()&x.k27ac_fold.isna()),'lost',sum(x[key].isna()&x.k27ac_fold.notna()),'changed',sum(x[key].notna()&x.k27ac_fold.notna()&~np.isclose(x[key],x.k27ac_fold)))
v=pd.DataFrame(rows)
print(v.to_string(index=False))
x[['loop_id',*cols,'logFC','as_staged','summit_bed','full_bed']].to_csv(out/'assignments.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
v.to_csv(out/'correlations.tsv',sep='\t',index=False)
