# investigations/polycomb/code/within_influence.py
"""Influential genes and strong H3K27me3 regions in within-gene K36 comparisons."""
from pathlib import Path

import numpy as np
import pandas as pd

from helpers import AUTO,TAB,find_overlaps,read,write
from me1_within import HALVES,OPPOSITE,delta,design,inputs,interaction,uncertainty
from side_evidence import chromosome_draws,welch4

PRIMARY=('map30','internal','k36','sequence','none')


def assignments(d,stage='initial',settings=PRIMARY):
    source=read(TAB/f'within_orientation_{stage}_weights.tsv.gz')
    mode,area,driver,scheme,baseline=settings
    q=source[(source['mode']==mode)&(source.area==area)&(source.driver==driver)&
             (source.match==scheme)&(source.baseline==baseline)]
    block=pd.Index(d.block)
    idx=block.get_indexer(q.block)
    assert np.min(idx)>=0 and len(np.unique(idx))==len(idx)
    np.testing.assert_array_equal(d.id.to_numpy()[idx],q.id)
    w=np.zeros((len(d),2))
    w[idx]=q[['high','low']].to_numpy()
    np.testing.assert_allclose(w.sum(axis=0),1.)
    assert np.min(w)>=0
    if settings==PRIMARY:
        pair=read(TAB/f'within_orientation_{stage}_pairs.tsv.gz')
        pair=pair[pair.match.eq('sequence')&pair.area.eq('internal')]
        assert len(pair)==36*1451 and pair.split.nunique()==36
        q0=np.zeros_like(w)
        for j,k in enumerate(['high','low']):
            indices=block.get_indexer(pair[k])
            assert indices.min()>=0
            np.testing.assert_array_equal(d.id.to_numpy()[indices],pair.id)
            np.add.at(q0[:,j],indices,pair.weight.to_numpy()/36.)
        np.testing.assert_allclose(q0,w,atol=1.e-12)
    return w


def aggregate(d,values,idx,n):
    v=np.zeros((n,*values.shape[1:]),dtype='f8')
    np.add.at(v,idx,values)
    return v


def gene_terms(d,w):
    # Every high and low group on one gene has the same weight. d currently
    # includes blocks outside the analysis, so retain only positive-weight genes.
    a=d[w.sum(axis=1)>0]
    q=a[['id','name','chrom','gene_bp','strand','in_701']].drop_duplicates().reset_index(drop=True)
    assert q.id.is_unique and len(q)>500 and set(q.chrom)==set(AUTO)
    use=d.id.isin(q.id)
    assert w[~use].sum()==0.
    idx=pd.Index(q.id).get_indexer(d.id[use])
    def sumby(x):
        return aggregate(q,x[use.to_numpy()],idx,len(q))
    ws=sumby(w)
    np.testing.assert_allclose(ws[:,0],ws[:,1],atol=1.e-14)
    q['mass']=ws[:,0]
    q['n_high']=sumby((w[:,0]>0).astype('f8'))
    q['n_low']=sumby((w[:,1]>0).astype('f8'))
    assert q.mass.gt(0).all() and np.isclose(q.mass.sum(),1.)
    return q,sumby


def peak_annotation(d):
    p=read(TAB/'me1_blocks_parts.tsv.gz')
    targets=read(TAB/'marker_same_threshold.bed.tsv.gz')
    ix=pd.Index(d.block).get_indexer(p.block)
    assert ix.min()>=0
    np.testing.assert_array_equal(np.bincount(ix,weights=p.bp),d.bp)
    fields={}
    for (marker,condition),s in targets.groupby(['mark','group']):
        i,j=find_overlaps(p,s).T
        left=np.maximum(p.start.to_numpy()[i],s.start.to_numpy()[j])
        right=np.minimum(p.end.to_numpy()[i],s.end.to_numpy()[j])
        length=np.bincount(ix[i],weights=right-left,minlength=len(d))
        assert np.min(length)>=0 and np.all(length<=d.bp)
        fields[marker+'_'+condition+'_bp']=length.astype('i8')
    out=d[['id','name','chrom','block','internal','bp']].copy()
    out=pd.concat([out,pd.DataFrame(fields)],axis=1)
    for m in ['adult','ac','ub']:
        c=out[m+'_ctrl_bp'];b=out[m+'_mut_bp']
        out[m+'_ever']=(c+b)>0
        out[m+'_new']=b.gt(0)&c.eq(0)
    return out


def components(arms):
    # For each library, log2(H/L) is partitioned over genes by distributing
    # (H-L) proportionally to the gene differences. The equivalent logarithmic
    # mean gives a stable expression close to equal H and L.
    a,b=arms[:,0],arms[:,1]
    h=a.sum(axis=0);l=b.sum(axis=0)
    assert np.all(h>0.) and np.all(l>0.)
    ratio=(h-l)/l
    f=np.divide(np.log1p(ratio),ratio,out=np.ones_like(h),where=ratio!=0.)
    signed=(a-b)*f[None,:]/l[None,:]/np.log(2.)
    y=np.log2(h/l)
    np.testing.assert_allclose(signed.sum(axis=0),y,atol=1.e-10)
    deleted=np.log2((h-a)/(l-b))
    assert np.isfinite(deleted).all()
    return signed,deleted,y


def annotate(d,w,genes,sumby,y,peaks):
    scores=genes.copy()
    v=(w.sum(axis=1)>0).astype('f8')
    internal=d.internal.to_numpy().astype('f8')
    scores['blocks_any']=sumby(v).astype('i8')
    scores['all_blocks']=sumby(internal).astype('i8')
    for field in ['adult_ctrl_bp','adult_mut_bp','adult_ever','adult_new','ac_ever','ub_ever']:
        present=(peaks[field].to_numpy()>0)
        scores[field+'_any']=sumby(v*present)>0.
        scores[field+'_all']=sumby(internal*present)>0.
    arms={}
    for lab in ['adult','early','me1','ac','k36']:
        sig=y[lab]
        by=sumby(w[:,:,None]*sig[:,None,:])
        arms[lab]=by
        sums=by.sum(axis=1)/scores.mass.to_numpy()[:,None]/2.
        scores[lab+'_amount']=sums.mean(axis=1)
        scores[lab+'_control']=sums[:,:sums.shape[1]//2].mean(axis=1)
        scores[lab+'_mutant']=sums[:,sums.shape[1]//2:].mean(axis=1)
        signed,deleted,totals=components(by)
        scores[lab+'_contribution']=delta(signed)
        scores[lab+'_deletion']=delta(deleted)-delta(totals)
        positive=1. if lab=='k36' else .025
        z=sumby((w[:,0]-w[:,1])[:,None]*np.log2(positive+sig))/scores.mass.to_numpy()[:,None]
        scores[lab+'_meanlog']=delta(z)
        if lab in ['adult','early']:
            for half,idx in HALVES.items():
                scores[lab+'_baseline_'+half]=sums[:,idx[:2]].mean(axis=1)
    for field in ['deletion','contribution','meanlog']:
        scores['interaction_'+field]=scores['adult_'+field]-scores['early_'+field]
    full=read(TAB/'coding_methyl_forms.tsv.gz').set_index('id').loc[scores.id]
    for f in ['me1','adult','q_me1','q_adult','early','adult_lfc','adult_q','early_lfc','interaction_lfc']:
        scores['gene_'+f]=full[f].to_numpy()
    return scores,arms


def from_ratio(scores,cols,selection,geography=None):
    # An across-gene ratio of sums of counts per kb is invariant to library
    # depth and the total of retained weights. Each library is used only once.
    masses=scores[selection]
    a=masses[:,0];b=masses[:,1]
    assert len(a)>0
    v=np.log2(a.sum(axis=0)/b.sum(axis=0))
    c,m=np.split(v,2)
    s=design(cols)(v)
    u=uncertainty(s)
    wl,wh=welch4([c,m],[-1,1])
    boot=np.full(2,np.nan)
    lo=hi=np.nan
    if geography is not None:
        resample=geography
        draws=resample(scores.reshape(len(scores),-1)*selection[:,None])
        high,low=np.split(draws,2,axis=1)
        valid=(np.min(draws,axis=1)>0)
        if valid.mean()>.99:
            boot=np.full(len(valid),np.nan)
            boot[valid]=delta(np.log2(high[valid]/low[valid]))
            lo,hi=np.quantile(boot[valid],[.025,.975])
        else:
            raise ValueError('too few nonzero chromosome resamples')
    return dict(**s,low=s['estimate']-u,high=s['estimate']+u,unpaired_low=wl,unpaired_high=wh,
           chr_low=lo,chr_high=hi,first=c.mean(),second=m.mean()),boot,v,[c,m]


def tests(q):
    n=len(q)
    yield 'all','all',np.ones(n,bool),True
    for field in ['adult_deletion','interaction_deletion','adult_amount','adult_control','adult_mutant','mass']:
        value=q[field].to_numpy()
        if 'deletion' in field:
            value=np.abs(value)
        order=np.argsort(-value,kind='stable')
        for k in [1,2,5,10,25,50,100,int(np.ceil(.10*n)),int(np.ceil(.25*n))]:
            keep=np.ones(n,bool)
            keep[order[:k]]=False
            yield field,'drop'+str(k),keep,k in [2,5,50,int(np.ceil(.10*n))]
    for field in ['adult_ctrl_bp_any','adult_mut_bp_any','adult_ever_any','adult_new_any','adult_ever_all','adult_new_all',
                  'ac_ever_any','ub_ever_any','in_701']:
        for g in [False,True]:
            keep=q[field].eq(g).to_numpy()
            if keep.sum()>=20:
                yield field,'present' if g else 'absent',keep,True
    for key in ['A','B']:
        index=np.argsort(-q['adult_baseline_'+key].to_numpy(),kind='stable')
        for frac in [.10,.25]:
            hit=np.zeros(n,bool)
            hit[index[:int(np.ceil(n*frac))]]=True
            yield 'start_'+key,'upper'+str(int(frac*100)),hit,True
            yield 'start_'+key,'rest'+str(int(frac*100)),~hit,True


def contrast(q,arms,meta):
    records=[];sources=[]
    draw=chromosome_draws(q.chrom.to_numpy())
    for field,code,selection,genome in tests(q):
        select='all'
        if field.startswith('start_'):
            select=OPPOSITE[field[-1]]
        label=dict(feature=field,test=code,n=selection.sum(),mass=q.mass[selection].sum(),evaluation=select,
                   n_chrom=q.chrom[selection].nunique())
        res={}
        for key in ['early','adult']:
            idx=HALVES[select] if select in HALVES else np.arange(8)
            y=arms[key][:,:,idx]
            s=meta[key].iloc[idx].reset_index(drop=True)
            r=from_ratio(y,s,selection,draw if genome else None)
            records.append(dict(**label,outcome=key,**r[0]))
            res[key]=r
            if field=='all':
                checks=read(TAB/'within_orientation_initial_effects.tsv')
                prev=checks.query("mode=='map30' and area=='internal' and driver=='k36' and match=='sequence' and measure=='ratio'")
                a=prev[prev.readout.eq(key)]
                np.testing.assert_allclose(r[0]['estimate'],a.estimate.item(),atol=1.e-8)
                np.testing.assert_allclose(q[key+'_contribution'].sum(),a.estimate.item(),atol=1.e-8)
        if genome:
            valid=np.isfinite(res['early'][1])&np.isfinite(res['adult'][1])
            assert valid.mean()>.99
            for k in res:
                source=list(res[k])
                source[1]=source[1][valid]
                res[k]=tuple(source)
        record=interaction(res['early'],res['adult'])
        records.append(dict(**label,outcome='adult_minus_early',**record))
    return pd.DataFrame(records)


def run():
    d,y,s,logs,_=inputs('map30','initial')
    w=assignments(d)
    g,fn=gene_terms(d,w)
    assert len(g)==1451
    peaks=peak_annotation(d)
    q,arms=annotate(d,w,g,fn,y,peaks)
    selected=peaks[['id','block','internal','adult_ctrl_bp','adult_mut_bp','adult_ever','adult_new']].copy()
    selected['high']=w[:,0];selected['low']=w[:,1]
    assert selected.loc[selected.high+selected.low>0,'internal'].all()
    for key in ['adult','interaction']:
        q[key+'_rank']=q[key+'_deletion'].abs().rank(method='first',ascending=False).astype('i8')
    out=contrast(q,arms,s)
    print(q.nsmallest(10,'adult_rank')[['name','chrom','mass','adult_amount','adult_contribution','adult_deletion',
           'interaction_deletion','adult_new_any']].round(5).to_string(index=False))
    print(out.query("feature in ['all','adult_deletion','interaction_deletion','adult_ever_any','adult_new_any'] and test in ['all','drop2','drop5','drop50','absent','present']")[
               ['feature','test','n','outcome','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))
    write(q,TAB/'within_influence_genes.tsv')
    write(out,TAB/'within_influence_effects.tsv')
    write(peaks,TAB/'within_influence_peaks.tsv.gz')
    write(selected,TAB/'within_influence_blocks.tsv.gz')
    records=[]
    for mark,m in arms.items():
        for arm,j in [('high',0),('low',1)]:
            records.append(pd.concat([q[['id','mass']],pd.DataFrame(m[:,j],columns=s[mark].key)],axis=1).assign(mark=mark,arm=arm))
    write(pd.concat(records,ignore_index=True),TAB/'within_influence_components.tsv.gz')


if __name__=='__main__':
    run()

