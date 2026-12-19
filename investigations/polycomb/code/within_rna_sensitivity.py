# investigations/polycomb/code/within_rna_sensitivity.py
"""Local RNA comparisons after depth harmonization and competing transcript checks."""
import gzip

import numpy as np
import pandas as pd
from scipy.stats import binom

from helpers import AUTO,COLUMNS,LENGTHS,M,TAB,counts,hash_file,read,write
from marker_parts import SOURCES,source
from me1_within import delta
from within_contribution import records,summary
from within_influence import gene_terms,components
from within_rna_test import eligible,comparison,infer,inputs,profiles


def annotations(d):
    t=read(TAB/'within_rna_parts.tsv.gz')
    t=t[t.block.ge(0)].reset_index(drop=True)
    j=pd.Index(d.block).get_indexer(t.block)
    assert np.min(j)>=0 and (d.id.to_numpy()[j]==t.id).all()
    path=M/'abc/reference/gencode.vM25.annotation.gtf.gz'
    prior=read(TAB/'marker_parts_transcripts.tsv').set_index('path')
    for f in [path,SOURCES['curated']]:
        assert hash_file(f)==prior.at[str(f),'sha']
    starts=[];genes=[];exons=set()
    with gzip.open(path,'rt') as h:
        for line in h:
            if line.startswith('#'):
                continue
            c,_,feature,a,b,_,strand,_=line.split('\t',7)
            if c not in AUTO or feature not in ['gene','transcript','exon']:
                continue
            start=int(a)-1;end=int(b)
            assert strand in ['+','-'] and start<end
            if feature=='transcript':
                starts.append((c,start if strand=='+' else end-1))
            elif feature=='gene':
                genes.append((c,start,end,strand))
            else:
                exons.add((c,max(0,start-100),min(LENGTHS[c],end+100)))
    raw=source(SOURCES['curated'])
    for r in raw[raw.chrom.isin(AUTO)].itertuples(index=False):
        starts.append((r.chrom,r.start if r.strand=='+' else r.end-1))
    assert len(starts)==prior.n_autosomal.sum()
    gen=pd.DataFrame(genes,columns=[*COLUMNS,'strand'])
    anti=np.zeros(len(t),bool)
    for strand in ['+','-']:
        select=t.strand.eq(strand)
        anti[select]=counts(t[select],gen[~gen.strand.eq(strand)])>0
    exon=counts(t,pd.DataFrame(sorted(exons),columns=COLUMNS))>0
    boundary=pd.DataFrame([(c,max(0,p-2000),min(LENGTHS[c],p+2001)) for c,p in set(starts)],columns=COLUMNS)
    near=counts(t,boundary)>0
    q=d[['id','name','chrom','block','strand']].copy()
    for key,a in [('opposite_annotation',anti),('exon',exon),('near_start',near)]:
        q[key]=np.bincount(j,weights=a,minlength=len(d))>0
    marks=read(TAB/'within_influence_peaks.tsv.gz')
    assert marks.block.equals(d.block)
    q['ac_peak']=marks.ac_ever
    q['me3_peak']=marks.adult_ever
    q['ub_peak']=marks.ub_ever
    q['noncoding_check']=q.opposite_annotation|q.exon|q.near_start
    write(q,TAB/'within_rna_annotation.tsv.gz')
    print('All exon, other annotation and transcript flags',q.iloc[:,5:].sum().to_dict(),flush=True)
    return q


def diagnostics(q,y,s):
    n=read(TAB/'within_rna_validation.tsv')
    assert n['sample'].eq(s.key).all()
    levels=y['sense']+y['opposite']
    rate=y['opposite'].sum(axis=0)/levels.sum(axis=0)
    n['opposite_fraction']=rate
    for key in ['mapped','old_assigned']:
        n[key+'_fraction']=n[key].min()/n[key]
    write(n,TAB/'within_rna_leakage.tsv')
    # Under a spatially uniform fraction of opposite reads, use the actual
    # count of both orientations to predict the probability of any such read.
    chance=100.*binom.sf(0,levels,rate[None,:])
    for label in ['sense','opposite']:
        a=y[label]
        yield label,'logHalf','difference',np.log2(a+.5)
        yield label,'logOne','difference',np.log2(a+1.)
        yield label,'any','difference',100.*(a>0)
        for k in ['mapped','old_assigned']:
            retained=n[k+'_fraction'].to_numpy(dtype='f8')
            for minimum in [1,2,5]:
                # Exact marginal expectation if each observed pair is retained
                # independently with probability set by this library's depth.
                prob=100.*binom.sf(minimum-1,a,retained[None,:])
                assert np.isfinite(prob).all() and np.all((prob>=0)&(prob<=100.))
                yield label,k+'_at_least_'+str(minimum),'difference',prob
    yield 'opposite','constant_fraction','difference',chance
    yield 'opposite','above_constant_fraction','difference',100.*(y['opposite']>0)-chance


def influence(q,s,y,d,w,g,fn,key):
    kb=q.intron_bp.clip(lower=1).to_numpy()/1000.
    rows=[];contribution=[];points=[]
    for label in ['sense','opposite']:
        rate=y[label]/kb[:,None]
        arms=fn(w[:,:,None]*rate[:,None,:])
        signed,deleted,ratios=components(arms)
        baseline=delta(ratios)
        change=delta(deleted)-baseline
        order=np.argsort(-np.abs(change),kind='stable')
        q0=g[['id','name','chrom','mass']].copy()
        q0['shift']=change
        q0['rank']=q0['shift'].abs().rank(method='first',ascending=False).astype(int)
        q0['contribution']=delta(signed)
        q0['density']=arms.sum(axis=1).mean(axis=1)/g.mass.to_numpy()
        points.append(q0.assign(**key,source=label))
        for count in [0,2,5,20,50,100]:
            keep=np.ones(len(g),bool)
            keep[order[:count]]=False
            agg=arms[keep].sum(axis=0)
            v=np.log2(agg[0]/agg[1])
            rows.append(dict(**key,source=label,drop=count,n=keep.sum(),ratio=delta(v),fraction_mass=g.mass[keep].sum()))
        for zero in ['carry','half']:
            stats,_,_=summary(g,arms,s,zero,'all')
            contribution.extend(records(dict(**key,source=label,empty=zero),stats))
    return rows,contribution,points


def run():
    d,_,_,_,_=inputs('map30','initial')
    q,s,y=profiles(d)
    attr=annotations(d)
    metrics=list(diagnostics(q,y,s))
    rows=[];libs=[];effects=[];points=[];decomp=[];support=[];failed=[]
    for driver in ['k36','me1']:
        chosen=comparison(d,driver)
        for filt in ['all','opposite_annotation','exon','near_start','noncoding_check','ac_peak','me3_peak','ub_peak']:
            a=q.copy()
            if filt!='all':
                a.loc[attr[filt],'intron_bp']=0
            key=dict(driver=driver,exclude=filt)
            mask=a.intron_bp.to_numpy()>=10000
            valid=mask[chosen.h]&mask[chosen.l]
            size=chosen.loc[valid].groupby('split').weight.sum().reindex(chosen.split.unique(),fill_value=0)
            if size.min()<=.20:
                failed.append(dict(**key,minimum=size.min(),reason='less than 20 percent original mass'))
                continue
            w,details=eligible(d,a,chosen,10000,key)
            support.extend(details)
            g,fn=gene_terms(d,w)
            if filt=='all':
                hold=read(TAB/'within_rna_weights.tsv.gz')
                hold=hold[hold.driver.eq(driver)&hold.minimum_bp.eq(10000)].set_index('block')
                check=hold[['high','low']].reindex(d.block,fill_value=0.).to_numpy()
                np.testing.assert_allclose(w,check,atol=1.e-9)
                r,t,p=influence(q,s,y,d,w,g,fn,key)
                rows.extend(r);decomp.extend(t);points.extend(p)
            for source0,label,method,z in metrics:
                stamp=dict(**key,source=source0,measure=label)
                u,b,h=infer(z,method,d,w,g,fn,s,stamp)
                u['upper_mean']=(w[:,0]@z).mean()
                u['lower_mean']=(w[:,1]@z).mean()
                effects.append(u)
                libs.append(b)
            print(driver,filt,len(g),'genes',flush=True)
    failure=pd.DataFrame(failed) if failed else pd.DataFrame(columns=['driver','exclude','minimum','reason'])
    e=pd.DataFrame(effects)
    for name,table in [('distribution',e),('restriction_support',pd.DataFrame(support)),('restriction_failures',failure),
        ('restriction_samples',pd.concat(libs,ignore_index=True)),('decomposition',pd.DataFrame(decomp)),
        ('influence',pd.DataFrame(rows)),('influence_genes',pd.concat(points,ignore_index=True))]:
        write(table,TAB/('within_rna_'+name+('.tsv.gz' if name in ['restriction_samples','influence_genes'] else '.tsv')))
    print(e.query("driver=='k36' and (measure=='logHalf' or (source=='opposite' and measure=='old_assigned_at_least_1'))")[
            ['exclude','source','measure','n_genes','estimate','low','high','chr_low','chr_high']].round(5).to_string(index=False))


if __name__=='__main__':
    run()

