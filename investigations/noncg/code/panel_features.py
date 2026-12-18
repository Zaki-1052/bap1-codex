# investigations/noncg/code/panel_features.py
"""Construct explicit features for independent 10 kb tiles and the full GST assay universe."""
import sys,os
from pathlib import Path
import pandas as pd
import numpy as np
import h5py
from pilot_extract import ROOT,OUT,AUT,sha256
from pilot_regions import WORK,LABELS,n_overlaps,COLS
from pilot_quantify import METHODS,SIDS,TRACKS,CTX,row_sum,load,rate
from panel_signals import BASE
from measure import ecolumns,qc_samples,tracks

RESULT=Path(os.environ['RAW'])/'features'
TABLES=ROOT/'mariner_hi-c/biomodal/downstream/plots/visualizations/tables'
HIST=['ac','me3','ub','atac','k4','k36me3','k27me1']
MORE=['ring','k36me2','z','zac','zub']
CXS=['CAC','CAother','CA','CTC','CAG','CAT','CAA','CC','CT','CY','CH','CCC','CTA','CTG','CTT','CCA','CCG','CCT']
assert {x for x in LABELS}.issubset(set(CXS))

def get_prior():
    path=TABLES/'56_mecp2_peak_annotated.tsv'
    d=pd.read_csv(path,sep='\t',usecols=['Chr','Start','End','Fold','FDR','cg_mc_log2fc','mecp2_class','cg_class','residual'])
    d=d.rename(columns={'Chr':'chr','Start':'start','End':'end','Fold':'prior_Fold','FDR':'prior_FDR'})
    d.start-=1
    ok=d.prior_Fold.notna()&np.isfinite(d.cg_mc_log2fc)
    assert d.shape[0]==202650 and ok.sum()==202574 and not d.duplicated(COLS).any()
    n=((d.mecp2_class=='MeCP2 Up')&(d.cg_mc_log2fc<=0)).sum()
    assert n==2726
    print('section 56 all contigs',str(path),sha256(path),'up, cg_log2fc<=0',n,'R2',np.corrcoef(d.prior_Fold[ok],d.cg_mc_log2fc[ok])[0,1]**2)
    return d

def pilot_data(chrom,h,key):
    cols=[]
    for t in TRACKS:
        cols.append(h[f'{t}/{key}/core'][:])
    core=np.stack(cols,axis=1)
    tile=np.stack([h[f'{t}/{key}/tiles'][:] for t in TRACKS],axis=1)
    return np.concatenate((core,tile))

def mark_features(q,attr,z):
    for stage,marks in [('adult',HIST+MORE+['gst']),('P12',['ub','me3','ac','gst']),('P13',['gst'])]:
        for mark in marks:
            sub=attr[(attr.stage==stage)&(attr.mark==mark)]
            general=sub[sub.role.isin(['primary','reference'])]
            groups={'':general}
            if stage=='adult' and mark=='gst':
                for k,b in sub.groupby('batch'):
                    groups['_'+str(k)]=b
            for suffix,g in groups.items():
                for window in ['','_w5']:
                    if window and not (g.track.iloc[0]+window in q): continue
                    base=stage+'_'+mark+suffix+window
                    ctr=g.loc[g.condition=='ctrl','track'].to_list()
                    mut=g.loc[g.condition=='mut','track'].to_list()
                    assert len(ctr)==len(mut) and len(ctr)>0
                    w=q[[t+window for t in ctr]].to_numpy().mean(1)
                    k=q[[t+window for t in mut]].to_numpy().mean(1)
                    assert np.isfinite(w).all() and np.isfinite(k).all()
                    z[base+'_ctrl']=w
                    z[base+'_mut']=k
                    z[base+'_diff']=k-w
                    z[base+'_log']=np.log2((k+.25)/(w+.25))
                    z[base+'_mid']=np.log2(.25+(k+w)/2)

def cg_features(q,meta,z):
    vals=q[ecolumns()].to_numpy().reshape(-1,16,2)*100
    groups={}
    for stage in ['P12','adult']:
        groups[stage]=(meta.stage==stage)
    for sub,m in [('female',meta.sex=='female'),('male',meta.sex=='male'),
                  ('b1',meta.batch.astype(str)=='1'),('b2',meta.batch.astype(str)=='2')]:
        groups['adult_'+sub]=(meta.stage=='adult')&m
    for stage,mask in groups.items():
        i=(mask&(meta.condition=='control')).to_numpy()
        j=(mask&(meta.condition=='mutant')).to_numpy()
        assert i.sum()==j.sum() and i.sum()>0
        a=vals[:,i,:].mean(axis=1)
        b=vals[:,j,:].mean(axis=1)
        for ctx,u,v in [('mCG',a[:,0],b[:,0]),('hCG',a[:,1],b[:,1]),('modCG',a.sum(1),b.sum(1))]:
            col=stage+'_'+ctx
            z[col+'_ctrl']=u
            z[col+'_mut']=v
            z[col+'_diff']=v-u
            z[col+'_mid']=(v+u)/2

def sample_features(q,n,m,z):
    # Store unregularized values with explicit zeros only when coverage confirms them.
    for ctx in CXS:
        ref=q[['motif_'+k for k in CTX[ctx]]].sum(axis=1).to_numpy()
        z['n_'+ctx]=ref
        x=row_sum(n,ctx)
        y=row_sum(m,ctx)
        assert (x<=ref[:,None]).all(),ctx
        for j,method in enumerate(METHODS):
            cols=slice(4*j,4*j+4)
            t=x[:,cols]
            v=y[:,cols]
            frac=rate(t,v)
            k=method+'_'+ctx
            z[k+'_min']=t.min(1)
            z[k+'_mean_n']=t.mean(1)
            z[k+'_ctrl']=frac[:,:2].mean(1)
            z[k+'_mut']=frac[:,2:].mean(1)
            z[k+'_diff']=z[k+'_mut']-z[k+'_ctrl']
            z[k+'_mid']=(z[k+'_ctrl']+z[k+'_mut'])/2
            # Contexts have different sequencing depth. Save pooled estimates as sensitivity.
            z[k+'_pooldiff']=rate(t[:,2:].sum(1),v[:,2:].sum(1))-rate(t[:,:2].sum(1),v[:,:2].sum(1))
            if ctx in ['CA','CAC','CC','CTC','CAother','CH']:
                for r,sid in enumerate(SIDS):
                    z[k+'_'+sid]=frac[:,r]
                    z[k+'_'+sid+'_n']=t[:,r]
                    z[k+'_'+sid+'_m']=v[:,r]

def overlap_features(t,anno,z):
    for mark in ['GST401','GSTbroad','K119ub','K27ac','ATAC','K27me3','K119ub_P12','gene']:
        a=anno[anno.feature==mark]
        z['overlap_'+mark]=n_overlaps(t,a)
        if mark=='gene': continue
        for g in ['up','down']:
            z['overlap_'+mark+'_'+g]=n_overlaps(t,a[a.group==g])

def make(chrom,d,prior,attr,meta,pc):
    q=pd.read_parquet(BASE/f'{chrom}.parquet').rename(columns={'chrom':'chr'})
    anno=d[d.chr==chrom].reset_index(drop=True)
    assert np.array_equal(q.loc[q.row>=0,'row'].to_numpy(),anno.row.to_numpy())
    with h5py.File(WORK/f'{chrom}.h5','r') as h:
        assert np.array_equal(h['row'][:],anno.row)
        assert list(h.attrs['labels'])==LABELS
        assert np.array_equal(h['tiles'][:][:-1],q.loc[q.row<0,'start'])
        n=pilot_data(chrom,h,'n')
        m=pilot_data(chrom,h,'m')
    keep=(q.row<0)|q.row.isin(anno.loc[anno.feature.isin(['GST401','GSTbroad','gene','K119ub','K27ac','ATAC','K27me3']),'row'])
    n=n[keep]
    m=m[keep]
    q=q.loc[keep].reset_index(drop=True)
    headers=['chr','start','end','row','center0','nref','ncg','n_gc_base','n_N','core_cre','core_artifact']+[c for c in q if c.startswith('nref_')]
    t=q[headers].merge(anno[['row','feature','group','Fold','FDR','Conc_ctrl','Conc_mut','gene_id','gene_name','n_same','cre','black','black_100k','cre_100k']],on='row',how='left',validate='one_to_one')
    t.loc[t.row<0,'feature']='tile'
    t.loc[t.row<0,'group']='tile'
    assert t.feature.notna().all() and np.array_equal(q.row,t.row)
    t=t.merge(prior[prior.chr==chrom],on=COLS,how='left',validate='many_to_one')
    subset=t.feature=='GST401'
    assert np.allclose(t.loc[subset,'prior_Fold'],t.loc[subset,'Fold'])
    assert np.allclose(t.loc[subset,'prior_FDR'],t.loc[subset,'FDR'])
    assert np.array_equal(q.row,t.row)
    t['width']=t.end-t.start
    t['GCpct']=100*t.n_gc_base/t.width
    t['cg_coverage']=t.ncg/t.nref
    t['block5M']=t.chr+'_'+(t.center0//5_000_000).astype(str)
    t['fold5']=(int(chrom[3:])-1)%5
    t['signal_ok']=~(t.core_cre|t.core_artifact)&(t.n_N==0)
    r=pc.loc[pc.chrom==chrom].set_index('start')
    t['pc1_ctrl']=r.wt.reindex((t.center0//25000)*25000).to_numpy()
    t['pc1_diff']=r.delta.reindex((t.center0//25000)*25000).to_numpy()
    z={}
    overlap_features(t,anno,z)
    mark_features(q,attr,z)
    cg_features(q,meta,z)
    sample_features(q,n,m,z)
    frame=pd.concat([t,pd.DataFrame(z)],axis=1)
    assert frame.columns.is_unique
    for k in frame.select_dtypes(include=['float64']):frame[k]=frame[k].astype('float32')
    del q,t,z,n,m
    tmp=Path(os.environ['TMPDIR'])/f'feature_{chrom}.parquet'
    frame.to_parquet(tmp,compression='zstd',index=False)
    os.replace(tmp,RESULT/f'{chrom}.parquet')
    print(chrom,frame.shape,frame.signal_ok.sum(),flush=True)

def get_frame(mark,columns=None):
    dfs=[]
    for chrom in AUT:
        dat=pd.read_parquet(RESULT/f'{chrom}.parquet',columns=columns,filters=[('feature','=',mark)])
        dfs.append(dat)
    df=pd.concat(dfs,ignore_index=True)
    if mark!='tile' and 'row' in df: df=df.sort_values('row').reset_index(drop=True)
    return df

if __name__=='__main__':
    RESULT.mkdir(exist_ok=True)
    d=load()
    prior=get_prior()
    attr=tracks()
    meta=qc_samples()
    pc=pd.read_csv(Path(os.environ['RESEARCH'])/'results/core/adult_pc1.tsv.gz',sep='\t')
    for chrom in AUT:
        make(chrom,d,prior,attr,meta,pc)
