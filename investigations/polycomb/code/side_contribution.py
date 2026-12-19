# investigations/polycomb/code/side_contribution.py
"""Within-location redistribution versus composition of pooled side contrasts."""
import numpy as np
import pandas as pd

from helpers import AUTO,TAB,read,write
from me1_within import HALVES,design,delta,uncertainty,interaction
from side_inference import REGIONS,signals
from side_evidence import chromosome_draws,welch4
from within_contribution import records,summary
from within_influence import gene_terms,assignments
from me1_within import inputs


def metadata():
    out={}
    for age in ['early','adult']:
        q=read(TAB/f'coding_{age}_libraries.tsv')
        alt=read(TAB/f'side_{age}_depth.tsv')
        assert q.key.equals(alt.key) and q.map30.equals(alt.map30)
        out[age]=q
    return out


def summed(w,values,area):
    left=values[area,'left'];right=values[area,'right']
    a=w[:,0,None];b=w[:,1,None]
    return np.stack([left*a+right*b,left*b+right*a],axis=1)


def fraction_ols(share,w,meta,draw):
    values=w@share
    observed=design(meta)(values)
    e=observed['estimate'];v=uncertainty(observed)
    a,b=np.split(values,2)
    lo,hi=welch4([a,b],[-1,1])
    boot=delta(draw(w[:,None]*share)/draw(w[:,None]))
    q,r=np.quantile(boot,[.025,.975])
    return dict(**observed,low=e-v,high=e+v,first=a.mean(),second=b.mean(),unpaired_low=lo,
                unpaired_high=hi,chr_low=q,chr_high=r),boot,values,[a,b]


def fixed_shares(q,arms,meta):
    # Expressions are percentages on the high-K36 side of the two locations
    # after removing every between-location difference in overall abundance.
    totals={k:z.sum(axis=1) for k,z in arms.items()}
    supported=np.column_stack(list(totals.values())).min(axis=1)>0
    out=[]
    for method in ['half','observed','add_half','add_two']:
        use=supported if method=='observed' else np.ones(len(q),bool)
        if use.sum()<50 or q.chrom[use].nunique()<5:
            out.append(dict(method=method,n=use.sum(),age='unsupported'))
            continue
        w=q.mass.to_numpy()[use]
        w=w/w.sum()
        draw=chromosome_draws(q.chrom.to_numpy()[use])
        pts={}
        for age,values in arms.items():
            denom=totals[age][use]
            upper=values[use,0]
            # For add_half/add_two use a prior on the fragment count scale.
            # At zero prior any empty high/low pair has fraction one half.
            p={'half':0.,'observed':0.,'add_half':.5,'add_two':2.}[method]
            correction=p*q.mass.to_numpy()[use,None]
            part=np.divide(upper+correction,denom+2*correction,
                           out=np.full_like(upper,.5),where=(denom+2*correction)>0)
            assert np.all((part>=0.)&(part<=1.))
            pts[age]=fraction_ols(100.*part,w,meta[age],draw)
            out.append(dict(method=method,n=use.sum(),age=age,**pts[age][0]))
        out.append(dict(method=method,n=use.sum(),age='adult_minus_early',
                        **interaction(pts['early'],pts['adult'])))
    return out


def decompose(q,arms,meta,key,expected):
    out=[];cross=[];locus=[]
    for zero in ['carry','half']:
        derived={}
        for k in ['early','adult']:
            result,point,combination=summary(q,arms[k],meta[k],zero,'all')
            np.testing.assert_allclose(result['center'][0],expected[k],atol=1.e-8)
            out.extend(records(dict(**key,zero=zero,age=k),result))
            derived[k]=result
            if zero=='carry':
                cross.append(combination.assign(**key,age=k))
                if key['scope']=='complete' and key['region']==key['where']:
                    locus.append(point.assign(**key,age=k))
        a=derived['early'];b=derived['adult']
        term=dict(center=b['center']-a['center'],jack=b['jack']-a['jack'],
                  omit=np.vstack([b['omit']-a['center'],b['center']-a['omit']]),
                  support={**b['support'],'any_zero':np.nan})
        out.extend(records(dict(**key,zero=zero,age='adult_minus_early'),term))
    return out,cross,locus


def side():
    d=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center']]
    assert d.landmark.is_unique and len(d)==4437
    meta=metadata()
    mode,keys,panel,_=next(signals('raw',d))
    assert mode=='map30' and keys==meta['early'].key.to_list()+meta['adult'].key.to_list()
    # Restore counts so the additive-prior sensitivities refer to fragments.
    panel={k:np.rint(v*np.r_[meta['early'].map30,meta['adult'].map30]/1.e6) for k,v in panel.items()}
    weights=read(TAB/'side_refit_weights.tsv.gz')
    old=read(TAB/'side_raw_inference.tsv.gz')
    ref=old.query("driver=='k36me2' and model=='local' and frac==.25 and mode=='map30' and measure=='ratio'")
    assert not ref.duplicated(['scope','region','where']).any()
    results=[];examples=[];pairs=[];fixed=[]
    for (scope,area),group in weights.groupby(['scope','region']):
        if scope not in ['complete','within_gene','nonoverlap','no_new','baseline_A','baseline_B']:
            continue
        z=group.set_index('landmark').reindex(d.landmark)[['left','right']].fillna(0).to_numpy()
        np.testing.assert_allclose(z.sum(axis=0),[.5,.5])
        use=z.sum(axis=1)>0
        a=z[use]
        q=d.loc[use,['landmark','chrom']].rename(columns={'landmark':'id'}).reset_index(drop=True)
        q['mass']=a.sum(axis=1)
        if len(q)<100 or set(q.chrom)!=set(AUTO):
            raise ValueError(('sparse comparison',scope,area,len(q),q.chrom.nunique()))
        for target in REGIONS if scope=='complete' else [area]:
            key=dict(scope=scope,region=area,where=target)
            s={k:v.copy() for k,v in meta.items()}
            values=summed(z,panel,target)[use]
            x={'early':values[:,:,:8],'adult':values[:,:,8:]}
            if scope in ['baseline_A','baseline_B']:
                cols=HALVES['B' if scope=='baseline_A' else 'A']
                x['adult']=x['adult'][:,:,cols]
                s['adult']=s['adult'].iloc[cols].reset_index(drop=True)
            compare=ref[(ref.scope==scope)&(ref.region==area)&(ref['where']==target)]
            assert len(compare)==1,(key,len(compare))
            r,c,g=decompose(q,x,s,key,compare.iloc[0])
            results.extend(r);pairs.extend(c);examples.extend(g)
            fixed.extend([{**key,**row} for row in fixed_shares(q,x,s)])
        print('processed',scope,area,len(q),flush=True)
    return pd.DataFrame(results),pd.DataFrame(fixed),pd.concat(pairs,ignore_index=True),pd.concat(examples,ignore_index=True)


def gene():
    d,y,meta,_,_=inputs('map30','initial')
    w=assignments(d)
    q,total=gene_terms(d,w)
    panels={}
    # Block rates are sufficient here. Restore a common 25 kb exposure
    # before applying the half- and two-read priors.
    for k in ['early','adult']:
        lib=meta[k]
        raw=y[k]*lib.map30.to_numpy()[None,:]*25000./1.e9
        panels[k]=total(w[:,:,None]*raw[:,None,:])
    out=pd.DataFrame(fixed_shares(q,panels,meta))
    prior=read(TAB/'within_contribution_initial_summary.tsv')
    z=prior.query("match=='sequence' and zero=='half' and subset=='all' and metric=='fixed_fraction'")
    a=out[out.method.eq('half')].set_index('age')
    np.testing.assert_allclose(a.loc[z.outcome,'estimate'].to_numpy(),z.estimate,atol=1.e-8)
    print('Gene fractions agree with the separate decomposition')
    return out


if __name__=='__main__':
    d,f,comb,genes=side()
    g=gene()
    d=d.rename(columns={'genes':'loci'})
    write(d,TAB/'side_contribution_effects.tsv')
    write(f,TAB/'side_contribution_fixed.tsv')
    write(comb,TAB/'side_contribution_pairs.tsv.gz')
    write(genes,TAB/'side_contribution_loci.tsv.gz')
    write(g,TAB/'within_contribution_fixed.tsv')
    print(d.query("scope=='complete' and region==where and zero=='carry'")[
             ['region','age','metric','loci','any_zero','estimate','chr_lo','chr_hi']].round(4).to_string(index=False))
    print(g[['method','age','n','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))

