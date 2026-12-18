# investigations/cell_identity/chromatin.py
"""Measure bulk effects at Eomes, fixed promoter windows, and independent rare-cell sites."""
import sys
from reference import HERE, OUT, save, focus
import numpy as np
import pandas as pd
from measure import fetch, qc_samples, ecolumns, cgrates, W, R
from pathlib import Path
sys.path.insert(0,str(HERE.parent/'development/code'))
from external_contrasts import test,PRIMARY
from scipy.stats import rankdata

L=W/'retained/lineage'
TSS=118478211
CG=qc_samples()
T=PRIMARY.loc[PRIMARY.mark.isin(['ub','me3','ac','atac'])].reset_index(drop=True)
assert T.stage.isin(['P12','adult']).all()

def contrast(value,condition,groups):
    if np.ptp(value)==0:
        # No estimated variance or t statistic for invariant windows.
        return dict(wt=value[0],mut=value[0],delta=0,n_ctrl=sum(~condition),n_mut=sum(condition))
    return test(value,condition,groups)

def assay(v):
    for (stage,mark),g in T.groupby(['stage','mark']):
        yield stage,mark,g.track,contrast(v[g.index],g.condition.eq('mut'),g.batch)

def summarize(rows,libs,key,signal,base=None):
    value=np.log2(signal/base) if base is not None else signal
    assert np.isfinite(value).all()
    for stage,mark,names,result in assay(value):
        rows.append(dict(**key,stage=stage,mark=mark,**result))
    libs.append(T[['track','stage','condition','batch','mark']].assign(**key,signal=signal-(.1 if key.get('scale')=='log2_plus_0.1' else 0),value=value))

def cg(rows,libs,key,dna):
    for stage,g in CG.groupby('stage'):
        groups=g.sex+'_'+g.batch.astype(str)
        for k,name in enumerate(['mc','hmc','total']):
            v=(dna[:,k] if k<2 else dna.sum(axis=1))[g.index]
            result=contrast(v,g.condition.eq('mutant'),groups)
            rows.append(dict(**key,stage=stage,mark=name,**result))
            libs.append(g[['sample_id','stage','condition','batch','sex']].assign(**key,mark=name,value=v))

def promoter():
    x=fetch('genes','tss')
    q=x.loc[x.name.eq('Eomes')]
    assert len(q)==1 and q.tss.iloc[0]==TSS and q.clean.all()
    e=q.index[0]
    ref=pd.read_table(OUT/'gene_context.tsv.gz')
    ok=ref.loc[ref.eligible].set_index('gene_id_unversioned')
    a=x.loc[x.clean&x.ensembl.isin(ok.index)&~x.overlapping_gene].copy()
    assert e in a.index and a.ensembl.is_unique
    effects=a[['name','ensembl','chrom','start','end','tss','nref','ncg']].copy()
    for col in ['adult_log2FoldChange','p12_log2FoldChange','adult_baseMean','p12_baseMean','frac_UBC','frac_Granule']:
        effects[col]=a.ensembl.map(ok[col])
    effects['adult_RNA']=effects.adult_log2FoldChange
    effects['P12_RNA']=effects.p12_log2FoldChange
    for (stage,mark),g in T.groupby(['stage','mark']):
        y=a[g.track].astype(float)
        gt=g.condition.eq('mut').to_numpy()
        effects[f'{stage}_{mark}_control']=y.loc[:,~gt].mean(axis=1)
        effects[f'{stage}_{mark}_absolute']=y.loc[:,gt].mean(axis=1)-y.loc[:,~gt].mean(axis=1)
        z=np.log2(y+.1)
        effects[f'{stage}_{mark}']=z.loc[:,gt].mean(axis=1)-z.loc[:,~gt].mean(axis=1)
    basis=[]
    for stage in ['P12','adult']:
        for mark in ['RNA','ac','me3','ub']+(['atac'] if stage=='adult' else []):
            col=stage+'_'+mark
            adverse=effects[col]*(1 if mark in ['me3','ub'] else -1)
            effects[col+'_rank']=adverse.rank(ascending=False,method='max')
            basis.append(col+'_rank')
    effects['worst_rank']=effects[basis].max(axis=1,skipna=False)
    save(effects.sort_values('worst_rank'),'promoter_context.tsv.gz')
    print('Promoters',len(effects),effects.loc[e].to_string())
    print(effects.sort_values('worst_rank')[['name']+basis+['worst_rank']].head(15).to_string(index=False))
    # Promoter, body and 1 kb windows around the locus.
    tiles=pd.read_parquet(W/'retained/regions/tiles/chr9.parquet',
                          columns=['chrom','start','end','nref','ncg']+ecolumns()+T.track.tolist(),
                          filters=[('start','>=',118438000),('start','<',118519000)])
    assert len(tiles)==81
    body=fetch('genes','body')
    regions=pd.concat([q.assign(region='promoter'),body.loc[body.name.eq('Eomes')].assign(region='body'),
                       tiles.assign(region='tile')],ignore_index=True)
    rows=[];libs=[];dna=[]
    y=cgrates(regions)*100
    for i,r in regions.iterrows():
        key={k:r[k] for k in ['region','start','end','nref','ncg']}
        signal=r[T.track].to_numpy(float)
        if r.region!='tile' and signal.min()>0:
            summarize(rows,libs,dict(**key,scale='log2'),signal,np.ones_like(signal))
        summarize(rows,libs,dict(**key,scale='log2_plus_0.1'),signal+.1,np.ones_like(signal))
        if r.ncg>0:cg(rows,dna,dict(**key,scale='percentage_points'),y[i])
    save(pd.DataFrame(rows),'locus_effects.tsv')
    save(pd.concat(libs),'locus_libraries.tsv.gz')
    save(pd.concat(dna),'locus_dna.tsv.gz')
    peaks=[]
    for mark in T.mark.unique():
        p=pd.read_table(R/'results/core'/f'{mark}.tsv.gz')
        peaks.append(p.loc[p.chrom.eq('chr9')&p.end.gt(118438000)&p.start.lt(118519000)].assign(mark=mark))
    save(pd.concat(peaks),'locus_diffbind.tsv')
    print(pd.DataFrame(rows).query("region=='promoter'")[['stage','mark','scale','wt','mut','delta','lo','hi','p_perm']].round(3))

if __name__=='__main__':promoter()
