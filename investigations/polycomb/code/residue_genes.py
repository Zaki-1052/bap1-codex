# investigations/polycomb/code/residue_genes.py
"""Test RNA and histone changes at gene landmarks nominated by the three-marker comparison."""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.stats import t

from branches import BalanceFailure,PerfectSeparationWarning,weigh
from gene_timing import designs
from helpers import TAB,read,write
from me1_within import interaction
from methyl_age import load,age_fit,LIBS,HELD
from side_evidence import chromosome_draws,population_contrast
from substrate import frequencies
from within_mask import summarize

POSITION=['local','tss','interior']
BASIC=['gene_control','ln_length','pos','hidden','gc','atac_c']
HISTONE=['ac_c','ac_d','ub_c','ub_d']
MEASURES=['early','adult','ac','me1']


def sources(stage):
    d,s,raw,earlier=load()
    z=read(TAB/f'residue_{stage}_confirmed_genes.tsv').set_index('landmark').loc[d.landmark].reset_index()
    a=read(TAB/'timing_genes.tsv.gz').set_index('landmark').loc[d.landmark]
    g=read(TAB/'methyl_disjoint_genes.tsv').set_index('landmark').loc[d.landmark]
    coord=read(TAB/'gene_location_sites.tsv.gz').set_index('landmark').loc[d.landmark]
    assert np.all(a.id10.to_numpy()==z.id10) and np.all(coord.id10.to_numpy()==z.id10)
    assert z.id10.equals(d.id10) and d.ensembl.is_unique
    for col in ['start','end','center','chrom']:
        np.testing.assert_array_equal(z[col],d[col])
    np.testing.assert_allclose(z.log2_adult_genotype,earlier[:,1])
    np.testing.assert_allclose(z.log2_early_genotype,earlier[:,0])
    z['ensembl']=d.ensembl
    z['at_701']=(coord.promoter_ok&coord.interior_ok).to_numpy()
    assert z.at_701.sum()==701
    z['ln_length']=np.log(g.length.to_numpy())
    for col in ['gene_control','length','pos']:
        z[col]=g[col].to_numpy()
    for label in ['early_genotype','adult_genotype','genotype_age_interaction']:
        v=a['log2_'+label].to_numpy()
        adj=a['padj_'+label].to_numpy()
        z[label+'_q']=adj
        z[label+'_change']=v
        z[label+'_down']=(v<0)&(adj<.05)
        z[label+'_up']=(v>0)&(adj<.05)
        z[label+'_untested']=~np.isfinite(adj)
        z[label+'_negative']=v<0
    if stage=='ub':
        previous=read(TAB/'residue_initial_confirmed_genes.tsv').set_index('landmark').loc[d.landmark]
        for key in ['confirmed','majority','profile_all']:
            np.testing.assert_array_equal(previous[key],z[key])
    assert (z.confirmed=='higher').sum()==44 and (z.confirmed=='lower').sum()==7
    assert (z.profile_all=='higher').sum()==108 and (z.profile_all=='lower').sum()==44
    return z,s,raw,earlier


def nominator(d,selection,control):
    upper=d[selection].eq('higher').to_numpy()
    if control=='lower':
        lower=d[selection].eq('lower').to_numpy()
    else:
        assert control=='others'
        lower=~upper
    return upper,lower


def assignments(d,label):
    for selection in ['confirmed','majority','profile_all']:
        for control in ['others']+(['lower'] if selection=='profile_all' else []):
            high,low=nominator(d,selection,control)
            keep=high|low
            group=d[keep].reset_index(drop=True)
            for method in ['direct','matched']+(['declines'] if control=='lower' else []):
                tag=dict(population=label,selection=selection,reference=control,method=method)
                details=dict(**tag,n=len(d),high=high.sum(),low=low.sum(),n_chr_high=d.chrom[high].nunique(),
                            n_chr_low=d.chrom[low].nunique())
                common=[] if method=='direct' else BASIC+HISTONE
                if method=='declines':
                    common=common+['all_me1','all_tri']
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',PerfectSeparationWarning)
                        h,l,check=weigh(high[keep],group[common].astype(float))
                    w=np.zeros((len(d),2));w[keep]=np.column_stack([h,l])
                    effective=1./(w*w).sum(axis=0)
                    details.update(high_ess=effective[0],low_ess=effective[1],max_weight=w.max(),
                           smd=check.weighted_smd.abs().max() if len(check) else 0.)
                    if min(effective)<15 or w.max()>.15 or min(details['n_chr_high'],details['n_chr_low'])<6:
                        raise BalanceFailure('Support below 15 effective genes or 6 chromosomes, or maximum weight over 0.15')
                except (BalanceFailure,PerfectSeparationWarning) as err:
                    yield tag,None,dict(**details,supported=False,reason=str(err))
                    continue
                np.testing.assert_allclose(w.sum(axis=0),1.)
                if common:
                    np.testing.assert_allclose((w[:,0]-w[:,1])@d[common].to_numpy(dtype=float),0.,atol=1.e-6)
                for field in BASIC+HISTONE+['all_me1','all_tri','all_k','length','logFC']:
                    value=d[field].to_numpy(dtype=float)
                    if np.isfinite(value).all():
                        a,b=w.T@value
                        details[field+'_higher']=a;details[field+'_control']=b
                yield tag,w,dict(**details,supported=True,reason='')


def rna(d,meta,raw,prior,w,fn,stamp):
    arms={'higher':np.array([1.,0.]),'comparison':np.array([0.,1.]),'difference':np.array([1.,-1.])}
    ages=['early','adult','adult_minus_early']
    held=set(LIBS[j] for j in HELD)
    chosen=meta.stage.eq('p12')|meta.public_name.isin(held)
    assert chosen.sum()==18
    mass=fn(w)
    assert mass.min()>0
    rows=[];samples=[]
    for set_name,selection in [('all',np.ones(len(meta),bool)),('held',chosen.to_numpy())]:
        s=meta[selection].reset_index(drop=True)
        z=raw[:,selection]
        x=designs(s)
        theta=np.linalg.lstsq(x,z.T,rcond=None)[0]
        coeff=np.column_stack([theta[-2],theta[-2]+theta[-1],theta[-1]])
        terms=np.stack([fn(v[:,None]*coeff)/mass[:,j,None] for j,v in enumerate(w.T)],axis=1)
        for label,a in arms.items():
            weight=w@a
            result=weight@z
            direct=age_fit(s,result)
            expected=weight@coeff
            historic=weight@prior
            b=np.einsum('i,kij->kj',a,terms)
            key=dict(**stamp,library_set=set_name,arm=label)
            for i,term in enumerate(ages):
                estimate,var,df=direct[i]
                np.testing.assert_allclose(estimate,expected[i],atol=1.e-8)
                margin=t.ppf(.975,df)*np.sqrt(var)
                lo,hi=np.quantile(b[:,i],[.025,.975])
                rows.append(dict(**key,age=term,estimate=estimate,low=estimate-margin,
                      high=estimate+margin,df=df,chr_low=lo,chr_high=hi,full_gene_model=historic[i]))
            samples.append(s[['public_name','stage','age_days','sex','condition','birth_date',
                          'collection_date']].assign(**key,score=result))
    return rows,samples


def markers(d,stage):
    result={}
    for mark in MEASURES+(['ub'] if stage=='ub' else []):
        library=read(TAB/f'coding_{mark}_libraries.tsv')
        check=read(TAB/f'gene_fragment_{mark}_depth.tsv')
        assert check.key.equals(library.key) and check.map30.equals(library.map30)
        observations=read(TAB/f'gene_fragment_{mark}_counts.tsv.gz')
        for area in POSITION:
            z=observations[(observations['mode']=='map30')&(observations.area==area)].set_index('ensembl').loc[d.ensembl]
            if area=='tss':
                assert z.bp.eq(2000).all()
            if area=='local':
                assert z.bp.eq(4001).all()
            y=z[library.key].to_numpy(dtype=float)
            rate=y*1.e9/library.map30.to_numpy()[None,:]/z.bp.to_numpy()[:,None]
            assert np.isfinite(rate).all() and rate.min()>=0
            n=len(library)//2
            if area=='local' and mark=='adult':
                np.testing.assert_array_equal(y[:,:n].sum(axis=1),d.ctrl_total)
                np.testing.assert_array_equal(y[:,n:].sum(axis=1),d.mut_total)
            result[mark,area]=(rate,library)
    return result


def profiles(d,panel,w,fn,stamp):
    estimates=[];lib=[];ages={}
    for scale in ['ratio','meanlog']:
        one={}
        for (mark,area),(values,s) in panel.items():
            v,b=population_contrast(values,*w.T,fn,statistic=scale,pseudo=.025)
            one[mark,area]=(v,b,s)
        for mark in sorted(set(key[0] for key in panel)):
            a,b,s=one[mark,'local']
            for area in ['tss','interior']:
                u,v,t0=one[mark,area]
                assert s.key.equals(t0.key)
                one[mark,'local_minus_'+area]=(a-u,b-v,s)
        for (mark,area),(obs,b,s) in one.items():
            f=summarize(obs,b,s)
            key=dict(**stamp,scale=scale,area=area,assay=mark)
            estimates.append(dict(**key,**f[0]))
            if mark in ['early','adult']:
                ages[mark,area]=f
            lib.append(pd.DataFrame(dict(key=s.key,condition=s.condition,collection=s.collection,
                     sex=s.sex,score=obs)).assign(**key))
        for area in [*POSITION,'local_minus_tss','local_minus_interior']:
            age=interaction(ages['early',area],ages['adult',area])
            estimates.append(dict(**stamp,scale=scale,area=area,assay='adult_minus_early',**age))
    return estimates,lib


def main(stage):
    d,s,raw,old=sources(stage)
    ref={};records=[];weights=[];rates=[];rna_effect=[];rna_lib=[];mark_effect=[];mark_lib=[]
    for block in ['all','located']:
        take=d.at_701.to_numpy() if block=='located' else np.ones(len(d),bool)
        x=d[take].reset_index(drop=True)
        fn=chromosome_draws(x.chrom.to_numpy())
        if block=='located':
            ref=markers(x,stage)
        for stamp,w,details in assignments(x,block):
            records.append(details)
            if w is None:
                print('Not supported',stamp,details['reason'],flush=True)
                continue
            weights.append(pd.DataFrame(dict(landmark=x.landmark,id=x.id10,higher=w[:,0],comparison=w[:,1])).assign(**stamp))
            rows,samples=rna(x,s,raw[take],old[take],w,fn,stamp)
            rna_effect.extend(rows);rna_lib.extend(samples)
            for event in [f'{a}_{flag}' for a in ['early_genotype','adult_genotype','genotype_age_interaction']
                         for flag in ['down','up','negative','untested']]:
                y=x[event].to_numpy(dtype=float)
                p,_=frequencies(x,w,y,dict(**stamp,event=event),fn)
                rates.append(p)
            if block=='located':
                v,m=profiles(x,ref,w,fn,stamp)
                mark_effect.extend(v);mark_lib.extend(m)
        print('Finished',block,'assignments',len(records),flush=True)
    integrated=d.copy()
    index=pd.Index(d.ensembl).get_indexer(d.ensembl[d.at_701])
    for (mark,area),(v,m) in ref.items():
        n=len(m)//2
        z=np.log2(v+.025)
        integrated.loc[index,mark+'_'+area+'_ctrl']=z[:,:n].mean(axis=1)
        integrated.loc[index,mark+'_'+area+'_delta']=(z[:,n:]-z[:,:n]).mean(axis=1)
    prefix='residue_genes_'+stage+'_'
    test=pd.DataFrame(rna_effect)
    marks=pd.DataFrame(mark_effect)
    for name,values in [('assignment.tsv',pd.DataFrame(records)),('weights.tsv.gz',pd.concat(weights,ignore_index=True)),
        ('events.tsv',pd.DataFrame(rates)),('rna.tsv',test),('rna_libraries.tsv.gz',pd.concat(rna_lib,ignore_index=True)),
        ('markers.tsv',marks),('marker_libraries.tsv.gz',pd.concat(mark_lib,ignore_index=True)),
        ('locations.tsv',integrated)]:
        write(values,TAB/(prefix+name))
    print(test[(test.population=='all')&(test.selection=='confirmed')&(test.library_set=='held')][
       ['method','arm','age','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))
    print(marks[(marks.selection=='confirmed')&(marks['scale']=='meanlog')&marks.assay.isin(['adult','ac'])][
      ['method','assay','area','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['initial','ub'])
    main(a.parse_args().stage)
