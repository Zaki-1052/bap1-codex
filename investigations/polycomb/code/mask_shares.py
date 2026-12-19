# investigations/polycomb/code/mask_shares.py
"""Reference and depth sensitivity of the within-locus H3K27me3 fraction."""
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from helpers import AUTO,TAB,read,write
from mask_effects import matrix,comparisons
from mask_quantify import MODES,PANEL
from me1_within import interaction
from side_contribution import chromosome_draws,fraction_ols


def no_counts(total,original,keep):
    # Choose a simple random subset without replacement. The probability
    # of retaining none of a given locus's R observed reads equals
    # C(original-keep,R)/C(original,R). Accumulate the product in R.
    assert 0<keep<=original and total.min()>=0 and total.max()<=original
    largest=int(np.max(total))
    k=np.arange(largest,dtype='f8')
    terms=np.maximum(0.,original-keep-k)/(original-k)
    values=np.r_[1.,np.cumprod(terms)]
    selected=np.unique(np.r_[np.arange(min(40,largest+1)),largest])
    test=hypergeom.pmf(0,original,selected,keep)
    np.testing.assert_allclose(test,values[selected],atol=2.e-9,rtol=1.e-7)
    return values[total]


def expected(full,total,samples):
    # The expected share is valid for equal-width positions only. Conditional
    # on a non-empty draw, expected counts are proportional to observed counts.
    x=full.copy()
    for j,s in samples.iterrows():
        p=no_counts(total[:,j],s.full,s.hard)
        x[:,j]=.5*p+(1.-p)*full[:,j]
    return x


def sides(samples,values):
    u=read(TAB/'mask_units.tsv.gz')
    reference=read(TAB/'mask_all_samples.tsv.gz')
    for family,model,area,v,weights in comparisons(u):
        if family!='sides' or model not in ['complete','within_gene']:
            continue
        left,right=np.split(weights,2)
        np.testing.assert_allclose(left,right[:,::-1])
        m=len(left)
        np.testing.assert_array_equal(v.key.iloc[:m],v.key.iloc[m:])
        assert v.bp.nunique()==1
        lib=reference[(reference.family==family)&(reference.model==model)&(reference.area==area)]
        data={};totals={}
        mass=left.sum(axis=1)
        for key in ['hard','full']:
            y=values[v.index,MODES.index(key),:].astype('i8')
            n=y[:m]+y[m:]
            hi=y[:m]*left[:,0,None]+y[m:]*left[:,1,None]
            lo=y[:m]*right[:,0,None]+y[m:]*right[:,1,None]
            ref=lib[lib.method==key].set_index('run').loc[samples.run]
            np.testing.assert_allclose(np.log2(hi.sum(axis=0)/lo.sum(axis=0)),ref.ratio,atol=1.e-8)
            data[key]=np.divide(hi,hi+lo,out=np.full_like(hi,.5),where=(hi+lo)>0)
            totals[key]=n
        meta=pd.DataFrame(dict(chrom=v.chrom.iloc[:m].to_numpy(),id=v.key.iloc[:m].to_numpy(),
             weight=mass,equal=True,split=0))
        yield dict(region=area,scheme=model),meta,data,totals


def blocks(samples):
    b=read(TAB/'within_mask_all_counts.tsv.gz')
    b=b[b.panel.eq('block')].copy()
    b['key']=b.key.astype(int)
    reference=read(TAB/'me1_blocks_positions.tsv.gz')
    assert b.key.to_list()==reference.block.to_list()
    np.testing.assert_array_equal(b.bp,reference.bp)
    p=read(TAB/'pair_shares_initial_positions.tsv.gz')
    high=pd.Index(b.key).get_indexer(p.high)
    low=pd.Index(b.key).get_indexer(p.low)
    assert min(high.min(),low.min())>=0
    for q in [high,low]:
        np.testing.assert_array_equal(p.gene,reference.id.to_numpy()[q])
    h=b.bp.to_numpy()[high];l=b.bp.to_numpy()[low]
    data={};totals={}
    old=read(TAB/'within_mask_all_effects.tsv')
    for method in ['hard','full']:
        counts=b[samples.run+'_'+method].to_numpy(dtype='i8')
        upper=counts[high]/h[:,None];lower=counts[low]/l[:,None]
        totals[method]=counts[high]+counts[low]
        data[method]=np.divide(upper,upper+lower,out=np.full_like(upper,.5),where=totals[method]>0)
        pooled=np.log2((p.sequence_none_raw.to_numpy()@upper)/(p.sequence_none_raw.to_numpy()@lower))
        for age,ids in samples.groupby('stage').indices.items():
            lab='early' if age=='P12' else 'adult'
            rec=old[(old.test=='k36')&(old.age==lab)&(old.method==method)]
            first,second=np.split(pooled[ids],2)
            np.testing.assert_allclose(second.mean()-first.mean(),rec.estimate.item(),atol=1.e-9)
    meta=pd.DataFrame(dict(chrom=b.chrom.to_numpy()[high],id=p.gene,equal=h==l,split=p.split))
    for scheme in ['sequence_none_raw','both_none_fractions']:
        yield dict(region='gene',scheme=scheme),meta.assign(weight=p[scheme]/36.),data,totals


def run():
    samples,values=matrix('all')
    roster=read(PANEL).set_index('run_accession').loc[samples.run].reset_index()
    assert samples.run.equals(roster.run_accession)
    assert samples.condition.equals(roster.condition)
    assert samples.stage.equals(roster.stage)
    assert np.all(samples.full>samples.hard)
    roster['key']=roster.run_accession
    results=[];sizes=[];libraries=[]
    for stamp,d,data,totals in [*sides(samples,values),*blocks(samples)]:
        assert np.isclose(d.weight.sum(),1.)
        assert np.all(np.isfinite(data['hard'])) and np.all(np.isfinite(data['full']))
        observed=(totals['hard']>0).all(axis=1)&(totals['full']>0).all(axis=1)
        for specify in ['all','equal_width','observed']:
            use=d.weight.gt(0.).to_numpy()
            if specify=='equal_width':
                if stamp['region']!='gene':
                    continue
                use&=d.equal.to_numpy()
            elif specify=='observed':
                use&=observed
            d1=d[use].reset_index(drop=True)
            support=dict(**stamp,subset=specify,pairs=len(d1),n_loci=d1.id.nunique(),
                         chromosomes=d1.chrom.nunique(),mass=d1.weight.sum())
            # Comparisons with too little joint coverage remain in the ledger.
            valid=support['n_loci']>=100 and support['mass']>=.15 and support['chromosomes']>=15
            sizes.append(dict(**support,used=valid))
            if not valid:
                print('insufficient support',support,flush=True)
                continue
            mass=d1.weight.to_numpy()
            if specify!='all' and stamp['region']=='gene':
                # Keep the same total weight for each K36 nomination.
                den=d1.groupby('split').weight.transform('sum').to_numpy()
                assert d1.split.nunique()==36
                mass=mass/den/36.
            mass=mass/mass.sum()
            draw=chromosome_draws(d1.chrom.to_numpy())
            values_by_reference={k:v[use] for k,v in data.items()}
            values_by_reference['full_minus_hard']=data['full'][use]-data['hard'][use]
            if d1.equal.all():
                thin=expected(data['full'][use],totals['full'][use],samples)
                values_by_reference['thin']=thin
                values_by_reference['thin_minus_hard']=thin-data['hard'][use]
                values_by_reference['full_minus_thin']=data['full'][use]-thin
            record={}
            for mode,x in values_by_reference.items():
                parts={}
                for stage,indices in roster.groupby('stage').indices.items():
                    assay=roster.iloc[indices].reset_index(drop=True)
                    assert assay.condition.tolist()==['ctrl']*4+['mut']*4
                    name='early' if stage=='P12' else 'adult'
                    r=fraction_ols(100.*x[:,indices],mass,assay,draw)
                    key=dict(**support,method=mode,age=name)
                    results.append(dict(**key,**r[0]))
                    record[mode,name]=r[0]['estimate']
                    table=pd.DataFrame(dict(sample=assay.key,condition=assay.condition,
                             sex=assay.sex,collection=assay.collection,measure=r[2]))
                    for method,total in totals.items():
                        table[method+'_empty_weight']=mass@(total[use][:,indices]==0)
                    libraries.append(table.assign(**key))
                    parts[name]=r
                combined=interaction(parts['early'],parts['adult'])
                results.append(dict(**support,method=mode,age='adult_minus_early',**combined))
                record[mode,'adult_minus_early']=combined['estimate']
            for age in ['early','adult','adult_minus_early']:
                for key in ['full_minus_hard','thin_minus_hard','full_minus_thin']:
                    if (key,age) in record:
                        a,b=key.split('_minus_')
                        np.testing.assert_allclose(record[a,age]-record[b,age],record[key,age],atol=1.e-9)
            print('assessed',support,'methods',len(values_by_reference),flush=True)
    out=pd.DataFrame(results)
    write(out,TAB/'mask_shares_effects.tsv')
    write(pd.DataFrame(sizes),TAB/'mask_shares_support.tsv')
    write(pd.concat(libraries,ignore_index=True),TAB/'mask_shares_libraries.tsv.gz')
    keep=out.scheme.isin(['complete','sequence_none_raw'])&out.age.eq('adult')
    print(out[keep][['region','subset','method','n_loci','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
