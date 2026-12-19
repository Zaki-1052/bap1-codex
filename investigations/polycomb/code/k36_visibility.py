# investigations/polycomb/code/k36_visibility.py
"""How much co-enrichment of K36me2 and K27me3 levels depends on shared reference masking?

Keep the K36 measurements and genomic locations fixed. Use the previously
aligned identical SRA spots for K27me3 under two mouse indices. Equal-depth
draws preserve overlap by subsampling fragments once per sample and trial.
"""
import numpy as np
import pandas as pd
import pysam
from scipy.stats import rankdata,spearmanr

from coding_joint import interval
from helpers import AUTO,TAB,FA,LENGTHS,read,write
from mask_effects import matrix
from mask_quantify import MODES,PANEL,position,source
from me1_forecast import signals
from me1_within import inputs
from methyl_groups import preparation

SEED=632770
TRIALS=20
WIDTH=10**9


def observed():
    d,_,k=preparation()
    m,_,y=signals(d,'adult','map30')
    all_regions=read(TAB/'mask_units.tsv.gz')
    loc=all_regions[all_regions.panel.eq('summit')].reset_index().set_index('key').loc[d.landmark]
    assert np.array_equal(d.chrom,loc.chrom)
    np.testing.assert_allclose(d.hidden,loc.hidden_fraction)
    center=d[['landmark','chrom','center','hidden']].copy()
    center['start']=center.center-2000
    center['end']=center.center+2001
    center['bp']=4001
    summary=[]
    with pysam.FastaFile(str(FA)) as genome:
        for r in center.itertuples(index=False):
            seq=genome.fetch(r.chrom,r.start,r.end).upper()
            assert len(seq)==4001
            summary.append(((seq.count('G')+seq.count('C'))/len(seq),seq.count('CG')/len(seq)))
    center[['GC','CG']]=summary
    center['location']=np.log1p(d.tss_dist)
    center['population']='exact'
    center['key']=center.landmark
    b,raw,meta,_,_=inputs('map30','initial')
    keep=(b.expressed&b.internal&b.groupby('id').internal.transform('sum').ge(2)).to_numpy()
    blocks=b[keep].reset_index(drop=True)
    assert len(blocks)==11509 and blocks.id.nunique()==1451
    blocks['key']=blocks.block.astype(str)
    blocks['population']='gene_interior'
    blocks['location']=blocks.midpoint
    blocks['center']=(blocks.start+blocks.end)//2
    assert m.key.equals(meta['adult'].key)
    areas=pd.concat([center,blocks],ignore_index=True)
    assert len(areas)==4752+11509
    common=['chrom','start','end']
    entry=center[common].copy().assign(row=np.arange(len(center)))
    parts=read(TAB/'me1_blocks_parts.tsv.gz')
    parts=parts[parts.block.isin(blocks.block)].copy()
    idx=pd.Index(blocks.block).get_indexer(parts.block)
    np.testing.assert_array_equal(parts.id,blocks.id.to_numpy()[idx])
    segments=pd.concat([entry,parts[common].assign(row=idx+len(center))],ignore_index=True)
    np.testing.assert_array_equal(np.bincount(segments.row,weights=segments.end-segments.start),areas.bp)
    np.testing.assert_array_equal(areas.chrom.to_numpy()[segments.row],segments.chrom)
    b_raw=raw['adult'][keep]
    bk=np.log2(raw['k36'][keep]+1.).reshape(len(blocks),2,6)
    k36=np.vstack([k,bk])
    k27=np.vstack([np.log2(y+.25),np.log2(b_raw+.025)])
    # The paired counts were collected in separate earlier programs for
    # the two region sets. Require direct recount agreement in both.
    roster,stored=matrix('adult')
    assert m.key.equals(roster.run)
    old=read(TAB/'within_mask_adult_counts.tsv.gz')
    old=old[old.panel.eq('block')].copy()
    old['block']=old.key.astype(int)
    by=old.set_index('block').loc[blocks.block]
    known={}
    for method in ['hard','full']:
        a=stored[loc['index'].to_numpy(),MODES.index(method),:]
        c=by[roster.run+'_'+method].to_numpy()
        known[method]=np.vstack([a,c]).astype('i8')
    return areas,segments,roster,k36,k27,known


def recount(areas,segments,roster,known):
    metadata=read(PANEL).set_index('run_accession').loc[roster.run].reset_index()
    assert metadata.run_accession.equals(roster.run)
    assert max(LENGTHS[c] for c in AUTO)<WIDTH
    offset=segments.chrom.str.removeprefix('chr').astype('i8').to_numpy()*WIDTH
    start=segments.start.to_numpy()+offset
    end=segments.end.to_numpy()+offset
    draws=np.empty((TRIALS,len(areas),len(roster)),dtype='i8')
    checks=[]
    def aggregate(v):
        return np.bincount(segments.row,weights=v,minlength=len(areas)).astype('i8')
    for index,r in enumerate(metadata.itertuples(index=False)):
        path,proof=source(r)
        q=pd.read_parquet(path,use_threads=False)
        assert len(q)==proof['posttrim']
        for method in ['hard','full']:
            tab=position(q,method)
            good=tab[tab.outcome.eq(5)]
            d=len(good)
            assert d==roster.at[index,method]==proof[method+'_high']
            keys=np.sort(good.ch.to_numpy(dtype='i8')*WIDTH+good.mid.to_numpy())
            l=np.searchsorted(keys,start);h=np.searchsorted(keys,end)
            np.testing.assert_array_equal(aggregate(h-l),known[method][:,index])
        n=int(roster.at[index,'hard'])
        assert n<d and len(keys)==d
        for trial in range(TRIALS):
            rng=np.random.default_rng([SEED,int(r.run_accession[3:]),trial])
            sampled=rng.choice(d,size=n,replace=False,shuffle=False)
            cumulative=np.zeros(d+1,dtype='i4')
            cumulative[sampled+1]=1
            np.cumsum(cumulative,out=cumulative)
            assert cumulative[-1]==n
            obs=aggregate(cumulative[h]-cumulative[l])
            if trial==0:
                direct=np.sort(keys[sampled])
                check=aggregate(np.searchsorted(direct,end)-np.searchsorted(direct,start))
                np.testing.assert_array_equal(check,obs)
            assert np.all((obs>=0)&(obs<=known['full'][:,index]))
            draws[trial,:,index]=obs
            checks.append(dict(trial=trial,run=r.run_accession,hard=n,full=d,used=int(cumulative[-1]),
                      all_regions=len(obs),zero=int((obs==0).sum()),direct_check=trial==0))
        print('Verified both indices and thinning',r.run_accession,n,d,flush=True)
    write(pd.DataFrame(checks),TAB/'k36_visibility_draws.tsv')
    return draws


def transform(counts,depth,areas):
    sites=areas.population.eq('exact').to_numpy()
    per_million=counts*1.e6/np.asarray(depth)[None,:]
    y=per_million.copy()
    y[~sites]*=1000./areas.bp.to_numpy()[~sites,None]
    offset=np.where(sites,.25,.025)
    return np.log2(y+offset[:,None])


def effects(first,second):
    return np.column_stack([first,second,second-first])


def covariates(d):
    z=d[['hidden','GC','CG','location']].astype(float).copy()
    z['length']=np.log(d.bp)
    z['CG']=np.log1p(z.CG*1000)
    assert np.isfinite(z.to_numpy()).all()
    # Polynomial indicators model visibility and local sequence gradients.
    # Center these within genes when conditioning intragenic signals.
    for key in list(z):
        if z[key].nunique()>2:
            z[key+'_2']=z[key]**2
            z[key+'_3']=z[key]**3
    z['gc_mask']=z.GC*z.hidden
    if d.population.iat[0]=='gene_interior':
        z=z-z.groupby(d.id).transform('mean')
    z=pd.concat([z,pd.get_dummies(d.chrom,dtype=float,drop_first=True)],axis=1)
    return {'unadjusted':z[[]],'visibility':z[['hidden','hidden_2','hidden_3']],'sequence':z}


def residuals(d,selector,values):
    # Re-rank both marks when a chromosome is omitted, then remove a fitted
    # mean rank for the supplied control variables. Use only retained rows.
    rank=rankdata(values[selector],axis=0)
    assert np.isfinite(rank).all()
    z=rank-rank.mean(axis=0)
    if d.shape[1]:
        v=d.to_numpy()[selector]
        v=v-v.mean(axis=0)
        x=v[:,v.std(axis=0)>1.e-10]
        x=x/x.std(axis=0)
        z=z-x@np.linalg.lstsq(x,z,rcond=None)[0]
    scale=np.sqrt((z*z).sum(axis=0))
    assert np.all(scale>0)
    return z/scale


def analyze(areas,k36,series):
    rows=[];sources=[];changes=[];summaries=[]
    original=read(TAB/'k36_overlap_levels.tsv')
    ages=['ctrl','mut','mut_minus_ctrl']
    for label,ii in areas.groupby('population').indices.items():
        d=areas.iloc[ii].reset_index(drop=True)
        x=k36[ii].mean(axis=2)
        def center(values):
            if label=='exact':
                return values
            tab=pd.DataFrame(values)
            return (tab-tab.groupby(d.id).transform('mean')).to_numpy()
        # Center before calculating the differences, matching the exact
        # arithmetic in the earlier rank analysis even for tied blocks.
        means=center(x)
        a=effects(means[:,0],means[:,1])
        observed={}
        for key,y in series.items():
            m=y[ii]
            pooled=center(np.column_stack([m[:,:4].mean(axis=1),m[:,4:].mean(axis=1)]))
            observed[key]=effects(pooled[:,0],pooled[:,1])
        table=d[['key','chrom','start','end','bp','hidden','GC','CG','location']].copy()
        table['population']=label
        columns={}
        for k,name in enumerate(ages):
            columns['k36_'+name]=a[:,k]
            for key in ['original','hard','full']:
                columns[key+'_'+name]=observed[key][:,k]
        sources.append(pd.concat([table,pd.DataFrame(columns)],axis=1))
        controls=covariates(d)
        main=['original','hard','full']
        draws=[k for k in observed if k.startswith('draw_')]
        assert len(draws)==TRIALS
        names=main+draws
        values=np.column_stack([a,*[observed[key] for key in names]])
        results={};estimates={}
        for omit in ['none',*AUTO]:
            use=d.chrom.ne(omit).to_numpy()
            n=len(names) if omit=='none' else len(main)
            for option,design in controls.items():
                # Individual thinnings contribute to the depth sensitivity
                # only. All chromosome intervals use the measured libraries.
                tmp=residuals(design,use,values[:,:3*(1+n)])
                x=tmp[:,:3]
                y=tmp[:,3:].reshape(len(tmp),n,3)
                rho=np.einsum('ia,ija->ja',x,y)
                for j,key in enumerate(names[:n]):
                    for k,age in enumerate(ages):
                        value=float(rho[j,k])
                        results[key,age,option,omit]=value
                        if omit=='none':
                            rows.append(dict(population=label,assay=key,group=age,adjustment=option,rho=value))
                            if key=='original' and option=='unadjusted':
                                actual=spearmanr(a[:,k],observed[key][:,k]).statistic
                                ref=original[(original.population==label)&(original.age==age)].rho.item()
                                np.testing.assert_allclose([actual,value],ref,atol=1.e-9)
        for key in main:
            for age in ages:
                for option in controls:
                    values=np.array([results[key,age,option,o] for o in ['none',*AUTO]])
                    estimates[key,age,option]=values
        def report(profile,tag):
            low,high=interval(profile[0],profile[1:])
            changes.append(dict(population=label,n=len(d),**tag,rho=profile[0],chr_low=low,
                             chr_high=high,min_drop=profile[1:].min(),max_drop=profile[1:].max()))
        for (key,age,option),v in estimates.items():
            tag=dict(assay=key,group=age,adjustment=option)
            report(v,dict(**tag,contrast='level'))
            if key=='full':
                report(v-estimates['hard',age,option],dict(**tag,contrast='full_minus_hard'))
                thin=np.array([results[t,age,option,'none'] for t in draws])
                summaries.append(dict(**tag,population=label,trials=len(thin),hard=estimates['hard',age,option][0],
                    full=v[0],thin_mean=thin.mean(),thin_min=thin.min(),thin_max=thin.max(),
                    thin_minus_hard=thin.mean()-estimates['hard',age,option][0]))
            if option!='unadjusted':
                report(v-estimates[key,age,'unadjusted'],dict(**tag,contrast='minus_unadjusted'))
        print('Verified coefficients',label,len(d),flush=True)
    write(pd.concat(sources,ignore_index=True),TAB/'k36_visibility_levels.tsv.gz')
    write(pd.DataFrame(rows),TAB/'k36_visibility_correlations.tsv')
    write(pd.DataFrame(summaries),TAB/'k36_visibility_thinning.tsv')
    out=pd.DataFrame(changes)
    write(out,TAB/'k36_visibility_effects.tsv')
    print(out[(out.contrast=='level')&out.adjustment.isin(['unadjusted','sequence'])][
        ['population','assay','group','adjustment','rho','chr_low','chr_high']].round(4).to_string(index=False))


def run():
    areas,segments,roster,k36,k27,known=observed()
    print('Recounting',len(areas),'regions from',len(segments),'segments, seed',SEED,flush=True)
    draws=recount(areas,segments,roster,known)
    panel={'original':k27}
    for key,v in known.items():
        panel[key]=transform(v,roster[key],areas)
    for i,w in enumerate(draws):
        panel[f'draw_{i}']=transform(w,roster.hard,areas)
    analyze(areas,k36,panel)


if __name__=='__main__':
    run()
