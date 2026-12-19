# investigations/polycomb/code/within_rna_test.py
"""Relative local RNA across internal gene blocks assigned by K36me2 or H3K27me1."""
import numpy as np
import pandas as pd

from helpers import R,TAB,read,write
from me1_within import HALVES,OPPOSITE,delta,design,inputs,uncertainty
from side_evidence import chromosome_draws,welch4
from within_influence import assignments,gene_terms
from within_rna_counts import LIBS,LABELS


def profiles(d):
    q=read(TAB/'within_rna_blocks.tsv.gz')
    assert q.block.equals(d.block) and q.id.equals(d.id)
    v=read(TAB/'within_rna_validation.tsv')
    assert v['sample'].to_list()==LIBS and len(v)==14
    source=read(R/'investigations/rna/tables/public_rnaseq_biology.tsv')
    s=source.set_index('public_name').loc[LIBS].reset_index()
    assert s.stage.eq('adult').all() and s.condition.to_list()==['ctrl']*7+['mut']*7
    for k in ['sex','age_days','collection_date','birth_date']:
        np.testing.assert_array_equal(s[k].to_numpy()[:7],s[k].to_numpy()[7:])
    s['collection']=s[['age_days','sex','birth_date','collection_date']].astype(str).agg('_'.join,axis=1)
    s['key']=s.public_name
    ref=read(TAB/'window_rna_metadata.tsv').set_index('sample').loc[LIBS]
    np.testing.assert_array_equal(s.age_days,ref.age_days)
    np.testing.assert_array_equal(s.sex,ref.sex)
    data={}
    for label in LABELS:
        z=read(TAB/f'within_rna_{label}.tsv.gz')
        assert z[['block','intron_bp','id']].equals(q[['block','intron_bp','id']])
        data[label]=z[LIBS].to_numpy(dtype='f8')
        assert np.min(data[label])>=0
    np.testing.assert_array_equal(data['sense'].sum(axis=0),v.assigned_blocks)
    np.testing.assert_array_equal(data['opposite'].sum(axis=0),v.opposite)
    assert np.all(data['no_clip_or_insertion']<=data['sense'])
    return q,s,data


def comparison(d,driver):
    if driver=='k36':
        q=read(TAB/'within_orientation_initial_pairs.tsv.gz')
        q=q[q.match.eq('sequence')&q.area.eq('internal')].copy()
        assert q.split.nunique()==36 and len(q)==36*1451
    else:
        q=read(TAB/'me1_within_initial_weights.tsv.gz')
        q=q[q['mode'].eq('map30')&q.area.eq('internal')&q.match.eq('position')].copy()
        q['split']=q.nomination
        assert set(q.split)==set(HALVES) and len(q)==2*1451
    idx=pd.Index(d.block)
    h=idx.get_indexer(q.high)
    l=idx.get_indexer(q.low)
    assert np.min(h)>=0 and np.min(l)>=0 and np.all(h!=l)
    for col in [h,l]:
        np.testing.assert_array_equal(d.id.to_numpy()[col],q.id)
        assert d.internal.to_numpy()[col].all() and d.expressed.to_numpy()[col].all()
    q['h']=h;q['l']=l
    if driver=='me1':
        q['selected_gap']=np.nan;q['held_gap']=np.nan
        for key in HALVES:
            f=q.split.eq(key)
            for target,name in [('selected_gap',key),('held_gap',OPPOSITE[key])]:
                x=d['me1_effect_'+name].to_numpy()
                q.loc[f,target]=x[h[f]]-x[l[f]]
    assert q.selected_gap.gt(0).all() and q.held_gap.notna().all()
    return q


def eligible(d,q,p,threshold,key):
    valid=q.intron_bp.ge(threshold).to_numpy()
    h=p.h.to_numpy();l=p.l.to_numpy()
    use=valid[h]&valid[l]
    chosen=p.loc[use].copy()
    groups=[]
    mass=np.zeros((len(d),2))
    n=chosen.split.nunique()
    assert n==p.split.nunique()
    for ident,t in chosen.groupby('split'):
        h=t.h.to_numpy();l=t.l.to_numpy()
        w=t.weight.to_numpy()
        total=w.sum()
        assert total>.20 and t.id.is_unique
        w=w/total
        mass[h,0]+=w/n
        mass[l,1]+=w/n
        pos=d.midpoint.to_numpy()[h]-d.midpoint.to_numpy()[l]
        length=q.intron_bp.to_numpy()[h]-q.intron_bp.to_numpy()[l]
        groups.append(dict(**key,split=ident,n=len(w),effective=1./(w@w),retained=total,
                 assigned=w@t.selected_gap.to_numpy(),held=w@t.held_gap.to_numpy(),
                 signed_midpoint=w@pos,signed_intron_length=w@length))
    np.testing.assert_allclose(mass.sum(axis=0),1.,atol=1.e-9)
    assert not (mass[~valid]>0).any()
    return mass,groups


def scores(y,q,w,definition):
    bp=q.intron_bp.to_numpy().clip(min=1)
    h,l=w.T
    if definition=='ratio':
        v=y*1000./bp[:,None]
        return v,'ratio'
    if definition=='meanlog':
        return np.log2((y+.5)*1000./bp[:,None]),'difference'
    raise ValueError(definition)


def infer(matrix,method,d,w,g,fn,s,key):
    active=w.sum(axis=1)>0
    h,l=w.T
    x=h@matrix;y=l@matrix
    per_gene_h=fn(h[:,None]*matrix)
    per_gene_l=fn(l[:,None]*matrix)
    m=g.mass.to_numpy()
    draw=chromosome_draws(g.chrom.to_numpy())
    if method=='ratio':
        values=np.log2(x/y)
        boot=np.log2(draw(per_gene_h)/draw(per_gene_l))
    else:
        assert method=='difference'
        values=x-y
        boot=draw(per_gene_h-per_gene_l)/draw(m[:,None])
    assert np.isfinite(values).all() and np.isfinite(boot).all()
    c,z=np.split(values,2)
    coef=design(s)(values)
    e=coef['estimate'];u=uncertainty(coef)
    lo,hi=np.quantile(delta(boot),[.025,.975])
    a,b=welch4([c,z],[-1,1])
    gdiff=delta((per_gene_h-per_gene_l)/m[:,None])
    if method=='difference':
        np.testing.assert_allclose(m@gdiff,e,atol=1.e-9)
    record=dict(**key,n_genes=len(g),n_blocks=active.sum(),effective_genes=1./(m@m),
               estimate=e,low=e-u,high=e+u,df=coef['df'],chr_low=lo,chr_high=hi,
               welch_low=a,welch_high=b,min_cross=z.min()-c.max(),max_cross=z.max()-c.min(),
               n_negative=(gdiff<0).sum(),n_positive=(gdiff>0).sum(),negative_mass=m@(gdiff<0),
               median_gene_difference=np.median(gdiff))
    samples=pd.DataFrame(dict(sample=s.key,collection=s.collection,condition=s.condition,
                               high=x,low=y,contrast=values)).assign(**key)
    genes=g[['id','name','chrom','mass']].assign(local_difference=gdiff,**key)
    return record,samples,genes


def run():
    d,raw,meta,_,_=inputs('map30','initial')
    q,s,counts=profiles(d)
    records=[];samples=[];genes=[];support=[];balances=[];weights=[]
    for driver in ['k36','me1']:
        pair=comparison(d,driver)
        for length in [5000,10000,15000]:
            key=dict(driver=driver,minimum_bp=length)
            w,stats=eligible(d,q,pair,length,key)
            support.extend(stats)
            use=w.sum(axis=1)>0
            weight=d.loc[use,['id','block','chrom']].assign(high=w[use,0],low=w[use,1],**key)
            weights.append(weight)
            g,fn=gene_terms(d,w)
            for label in ['early','adult','ac','me1','k36']:
                if label==driver:
                    continue
                y=raw[label];m=meta[label]
                a,b,z=infer(y,'ratio',d,w,g,fn,m,dict(**key,source=label,measure='ratio'))
                records.append(a);samples.append(b)
                pseudo=1. if label=='k36' else .025
                a,b,z=infer(np.log2(y+pseudo),'difference',d,w,g,fn,m,dict(**key,source=label,measure='meanlog'))
                records.append(a);samples.append(b)
            for label,y in counts.items():
                for definition in ['meanlog','ratio']:
                    v,rule=scores(y,q,w,definition)
                    a,b,z=infer(v,rule,d,w,g,fn,s,dict(**key,source=label,measure=definition))
                    a['zero_upper']=np.average(w[:,0]@(y==0))
                    a['zero_lower']=np.average(w[:,1]@(y==0))
                    records.append(a);samples.append(b)
                    if length==10000 and definition=='meanlog':
                        genes.append(z)
            for col in ['GC','CG','hidden','midpoint','bp']:
                t=d[col].to_numpy()
                balances.append(dict(**key,variable=col,high=w[:,0]@t,low=w[:,1]@t))
            print(driver,length,len(g),'genes',use.sum(),'blocks',flush=True)
    out=pd.DataFrame(records)
    for field,value in [('support',pd.DataFrame(support)),('balance',pd.DataFrame(balances)),('effects',out),
          ('samples',pd.concat(samples,ignore_index=True)),('genes',pd.concat(genes,ignore_index=True)),
          ('weights',pd.concat(weights,ignore_index=True))]:
        extension='.tsv.gz' if field in ['genes','weights','samples'] else '.tsv'
        write(value,TAB/('within_rna_'+field+extension))
    print(out.query("minimum_bp==10000")[['driver','source','measure','n_genes','estimate','low','high',
                          'chr_low','chr_high','n_negative','negative_mass','zero_upper']].round(4).to_string(index=False))


if __name__=='__main__':
    run()

