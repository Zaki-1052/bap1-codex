# investigations/discordance/code/regions.py
"""Freeze interval identities, masks and the selection rules before measuring DNA."""
from pathlib import Path
from itertools import combinations,product
import numpy as np
import pandas as pd
from common import R,W,L,OUT,FA,AUTO,LENGTHS,blacklists,bed,read,write,overlap_mask,hash_file

HERE=Path(__file__).resolve().parents[1]
TAB=HERE/'results'
BIG=W/'retained/discordance'
TEMP=R/'investigations/temporal_order/results'
FUN=L/'workdir/Func_annotation_v2'
PEAKS=FUN/'subtracted_bedfiles/consensus/Epi'
AC=PEAKS/'K27ac_ctrl.bed'
ATAC=PEAKS/'ATAC_ctrl.bed'
FATE=R/'investigations/valleys/results/chromatin_per_peak.parquet'
WINDOW=R/'investigations/acquisition/results/windows.parquet'
KEY=['chrom','start','end']
# Each zone is a union of two half-open arms, or the original interval.
ZONES={'core':(0,250),'edge':(250,500),'near':(500,1000),'mid':(1000,2000),
       'next':(2000,3000),'outer':(3000,12500),'far':(12500,25000),
       'region':(0,12500),'center1k':(0,500),'full':None}
ADDED=pd.DataFrame([['chr8',30000000,72000000]],columns=KEY)
MASK=pd.concat([*blacklists().values(),bed(FUN/'mm10_gaps.bed'),ADDED],ignore_index=True)

def make_regions():
    peaks=bed(AC)
    p=peaks.loc[peaks.chrom.isin(AUTO)].reset_index(drop=True)
    p['id']=p.chrom+':'+p.start.astype(str)+'-'+p.end.astype(str)
    assert p.id.is_unique and p.id.tolist()==read(TEMP/'element_effects.tsv.gz').id.tolist()
    assert len(p)==19105
    p['midpoint']=(p.start+p.end)//2
    out=p.midpoint.to_numpy().copy()
    at=bed(ATAC)
    p['n_atac']=0
    for c,g in p.groupby('chrom'):
        a=at[at.chrom==c]
        mids=np.sort(((a.start+a.end)//2).to_numpy())
        lo=mids.searchsorted(g.start)
        hi=mids.searchsorted(g.end)
        p.loc[g.index,'n_atac']=hi-lo
        for i,j,k,m in zip(g.index,lo,hi,g.midpoint,strict=True):
            if k>j:out[i]=mids[j:k][np.argmin(abs(mids[j:k]-m))]
    p['center']=out
    p['panel']='element'
    p['ref']=np.arange(len(p))
    w=pd.read_parquet(WINDOW,columns=KEY+['center','n'])
    assert len(w)==131550 and (w.end-w.start==500).all()
    w['panel']='window'
    w['ref']=np.arange(len(w))
    w['id']='W'+w.ref.astype(str)
    v=pd.read_parquet(FATE,columns=['row','center','chrom','group','early','late'])
    v=v.drop_duplicates(['row','center','chrom','group']).rename(columns={'row':'ref'}).copy()
    assert v.ref.is_unique and len(v)==879
    v['start']=v.center-200
    v['end']=v.center+201
    v['panel']='ring'
    v['id']='R'+v.ref.astype(str)
    x=pd.concat([p,w,v.drop(columns=['early','late','group'])],ignore_index=True)
    x['row']=np.arange(len(x))
    assert x.id.is_unique and (x.start<=x.center).all() and (x.center<x.end).all()
    x['chr_n']=x.chrom.str[3:].astype(int)
    x['width']=x.end-x.start
    x['full_clean']=~overlap_mask(x,MASK)
    for radius,label in [(12500,'clean'),(25000,'far_clean')]:
        check=x[KEY].copy()
        check['start']=np.minimum(x.start,x.center-radius)
        check['end']=np.maximum(x.end,x.center+radius)
        x[label]=~overlap_mask(check,MASK)
    assert ((x.center-25000>=0)&(x.center+25000<=x.chrom.map(LENGTHS))).all()
    genes=read(OUT/'genes.tsv.gz')
    t=genes.loc[genes.gene_type=='protein_coding'].copy()
    t['start']=t.tss-2000
    t['end']=t.tss+2001
    point=x[KEY].copy()
    point['start']=x.center
    point['end']=x.center+1
    x['prom']=overlap_mask(point,t)
    x['island']=overlap_mask(point,read(OUT/'islands.tsv.gz'))
    x['distal']=~(x.prom|x.island)
    q=point.copy()
    q['start']=x.center-12500
    q['end']=x.center+12500
    x['active25']=0
    for c,g in q.groupby('chrom'):
        t=p[p.chrom==c]
        x.loc[g.index,'active25']=np.sort(t.start).searchsorted(g.end)-np.sort(t.end).searchsorted(g.start,'right')
    print(x.groupby('panel').agg({'ref':'size','full_clean':'sum','clean':'sum','far_clean':'sum','prom':'sum','island':'sum','distal':'sum'}))
    print('ATAC centers:',(p.n_atac>0).sum(), 'single:',(p.n_atac==1).sum())
    x.to_parquet(TAB/'regions.parquet',index=False)
    return x

def boundaries(x,zone):
    center=x.center.to_numpy(np.int64)
    pair=ZONES[zone]
    if pair is None:
        u=x.start.to_numpy(np.int64)
        v=x.end.to_numpy(np.int64)
        return np.column_stack([u,v,v,v])
    i,j=pair
    return np.column_stack([center-j,center-i,center+i,center+j])

def sum_at(prefix,idx):
    a,b,c,d=idx.T
    return (prefix[b]-prefix[a])+(prefix[d]-prefix[c])

def select_elements(p):
    """Replicate original date selections and define a multiplicative-scale-invariant ranking."""
    L=read(TEMP/'libraries.tsv')
    C=read(TEMP/'peak_counts.tsv.gz',index_col='id')
    assert np.array_equal(p.id,C.index)
    assert C.columns.tolist()==L.name.tolist() and L.name.is_unique
    X=(C.to_numpy()+0.5)/L.readable_total.to_numpy()*1e6
    folds={}
    for age,m in product(['adult','P12'],['ub','ac']):
        idx=L.mark.eq(m)&L.age.eq(age)
        D=[]
        for d,t in L.loc[idx].groupby('date',sort=True):
            v=[X[:,t.index[t.genotype==k]].mean(axis=1) for k in ['ctrl','mut']]
            D.append([np.log2(v[1]/v[0]),np.log2(v[0])])
        days=sorted(L.date[idx].unique())
        mat=np.stack(D,axis=2).transpose(1,0,2)
        assert mat.shape==(len(C),2,len(days))
        folds[m,age]=days,mat
    elig=np.all([C[L.name[L.mark.eq(m)&L.age.eq('adult')]].sum(axis=1)>=60 for m in ('ub','ac')],axis=0)
    np.testing.assert_array_equal(elig,read(TEMP/'element_effects.tsv.gz').base_ok)
    checks=read(TEMP/'heldout_groups.tsv')
    keys=checks[['ub_sel','ac_sel']].drop_duplicates().reset_index(drop=True)
    assert len(keys)==36
    keys['split']=keys.index
    write(keys,TAB/'splits.tsv')
    records=[]
    for i,s in keys.iterrows():
        a={}
        for m in ['ub','ac']:
            ds,mat=folds[m,'adult']
            use=np.isin(ds,s[m+'_sel'].split('|'))
            a['sel_'+m]=mat[:,0,use].mean(axis=1)
            a['hold_'+m]=mat[:,0,~use].mean(axis=1)
            a['base_'+m]=mat[:,1,~use].mean(axis=1)
            a['P12_'+m]=folds[m,'P12'][1][:,0].mean(axis=1)
            a['early_'+m]=folds[m,'P12'][1][:,1].mean(axis=1)
        u,a1=a['sel_ub'],a['sel_ac']
        hi,loss,flatU,flatA=u>=.5,a1<=-.5,abs(u)<.15,abs(a1)<.15
        choices=['both','U','A','upup','neither']
        a['group']=np.select([hi&loss,hi&flatA,flatU&loss,hi&(a1>=.5),flatU&flatA],choices,default='other')
        # Percentiles depend on per-element log differences. Replacing a whole date
        # difference by itself plus a constant preserves these ranks.
        u1,u2,u3=np.quantile(u[elig],[.3,.6,.7])
        a1q,a2,a3=np.quantile(a1[elig],[.3,.4,.7])
        hx=u>=u3
        lx=a1<=a1q
        uref=(u>u1)&(u<=u2)
        aref=(a1>a2)&(a1<=a3)
        a['rank']=np.select([hx&lx,hx&aref,uref&lx,(a1>=a3)&hx,uref&aref],choices,default='other')
        d=pd.DataFrame(a)
        d['ref']=p.ref.to_numpy()
        d['split']=i
        d=d.loc[elig].copy()
        chk=checks[checks.ub_sel.eq(s.ub_sel)&checks.ac_sel.eq(s.ac_sel)].reset_index(drop=True)
        for j,g in enumerate(choices):
            sel=d.loc[d.group==g]
            assert len(sel)==chk.n[j]
            if len(sel)<20:continue
            for k,orig in [('hold_ub','adult_ub_heldout'),('hold_ac','adult_ac_heldout'),('P12_ub','p12_ub'),('P12_ac','p12_ac')]:
                assert abs(sel[k].mean()-chk[orig][j])<1e-10
        records.append(d)
    result=pd.concat(records,ignore_index=True)
    result.to_parquet(TAB/'selections.parquet',index=False,compression='zstd')
    print('All 180 previous date-split sizes and every available held mean recovered.')
    print(result.groupby('group')[['hold_ub','hold_ac','P12_ub','P12_ac']].mean())

def main():
    paths=[AC,ATAC,WINDOW,FATE,OUT/'genes.tsv.gz',OUT/'islands.tsv.gz',FUN/'mm10_gaps.bed',
           R/'investigations/acquisition/results/tiles.tsv',R/'investigations/acquisition/results/libraries.tsv',
           *[TEMP/k for k in ['libraries.tsv','peak_counts.tsv.gz','element_effects.tsv.gz','heldout_groups.tsv']]]
    write(pd.DataFrame([[str(v),v.stat().st_size,hash_file(v)] for v in paths],columns=['path','bytes','sha256']),TAB/'sources.tsv')
    write(MASK,TAB/'mask.tsv.gz')
    reg=make_regions()
    select_elements(reg.query("panel=='element'"))

if __name__=='__main__': main()
