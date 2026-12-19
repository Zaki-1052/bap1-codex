# investigations/polycomb/code/mask_effects.py
"""Compare the same library and chromosome contrasts before and after changing the reference."""
import argparse
import numpy as np
import pandas as pd

from age_interaction import estimate as age_effect
from helpers import TAB, hash_file, read, write
from mask_compare import PANEL, STORE
from mask_quantify import MODES, SCOPES
from side_evidence import chromosome_draws, effect, fixed_weights

SCALES=['hard','full','hard_unique','full_unique']
COMPARISONS=[('full','hard'),('full_unique','hard_unique')]


def matrix(scope):
    meta=read(PANEL).iloc[:SCOPES[scope]]
    out=read(TAB/f'mask_{scope}_metrics.tsv')
    proof=read(TAB/f'mask_{scope}_proofs.tsv').set_index('run')
    assert meta.run_accession.equals(out.run) and meta.label.equals(out.label)
    assert meta.stage.equals(out.stage) and meta.condition.equals(out.condition) and meta.rep.equals(out.rep)
    data=[]
    for r in out.itertuples(index=False):
        path=STORE/(r.run+'_counts.npz')
        assert hash_file(path)==proof.at[r.run,'sha']
        with np.load(path) as f:
            data.append(f['values'])
    samples=out.sort_values(['stage','condition','rep']).copy()
    x=np.stack(data,axis=2)[:,:,samples.index]
    if scope=='all':
        assert samples.stage.tolist()==['P12']*8+['adult']*8
    if scope!='pilot':
        assert samples.rep.tolist()==[1,2,3,4]*(len(samples)//4)
        assert samples.condition.tolist()==(['ctrl']*4+['mut']*4)*(len(samples)//8)
    return samples.reset_index(drop=True),x


def centers(units):
    """Scope early and adult H3K27me3 and RNA comparisons using their original membership and weights."""
    x=units[units.panel.eq('summit')].copy()
    assert x.key.nunique()==len(x)==5037
    w=read(TAB/'timing_weights.tsv.gz')
    for (panel,method),u in w.groupby(['population','rule']):
        if method not in ['base','balance_A','balance_B','balance_all']:
            continue
        assert u.landmark.is_unique and u.landmark.isin(x.key).all()
        y=x[x.key.isin(u.landmark)]
        assert len(y)==len(u)
        vals=u.set_index('landmark').loc[y.key,['upper','lower']].to_numpy()
        yield panel+'_'+method,y,vals
    old=read(TAB/'joint_weights_all.tsv.gz')
    old=old[old.test.eq('combined')&old['mode'].eq('loc')].set_index('landmark')
    assert old.index.is_unique and old.index.isin(x.key).all()
    z=x[x.key.isin(old.index)]
    yield 'joint_loc',z,old.loc[z.key,['w_high','w_low']].to_numpy()
    d=read(TAB/'joint_sites_all.tsv.gz').set_index('landmark')
    assert d.index.isin(x.key).all() and d.relative_new.sum()==54
    q=x.key.isin(d.index)
    y=x[q]
    high=d.loc[y.key,'relative_new'].to_numpy()
    yield 'acquired',y,np.column_stack([high/high.sum(),(~high)/(~high).sum()])


def comparisons(units):
    # Every contrast is represented as a matrix of first-arm and second-arm weights.
    # In a paired side comparison the two sides are stacked per chromosome in fixed order.
    for tag,x,w in centers(units):
        yield 'summit',tag,'center',x,w
    for (tag,area),w in fixed_weights(extra=True).items():
        if tag not in ['complete','extended','within_gene','nonoverlap','full','raw']:
            continue
        left=units[units.panel.eq('left')&units.region.eq(area)]
        right=units[units.panel.eq('right')&units.region.eq(area)]
        assert left.key.equals(right.key.reset_index(drop=True).set_axis(left.index))
        assert np.array_equal(left.chrom,right.chrom)
        assert w.index.isin(left.key).all() and w.index.is_unique
        left=left[left.key.isin(w.index)]
        right=right[right.key.isin(w.index)]
        assert len(left)==len(right)==len(w)
        a=w.loc[left.key].to_numpy()
        np.testing.assert_allclose(a.sum(axis=0),[.5,.5])
        # Reverse the left/right weights to obtain the paired lower group.
        yield 'sides',tag,area,pd.concat([left,right]),np.vstack([a,a[:,::-1]])
    weights=read(TAB/'gene_cross_weights.tsv.gz').query("scheme=='projection'")
    g=read(TAB/'gene_location_sites.tsv.gz').set_index('landmark').loc[weights.landmark]
    np.testing.assert_array_equal(g.id10,weights.id10)
    assert g.ensembl.nunique()==len(g)==701
    grp=weights[['high','low']].set_axis(g.ensembl)
    for area in ['local','tss','interior']:
        x=units[units.panel.eq('gene')&units.region.eq(area)]
        assert x.key.nunique()==len(x)==701
        yield 'gene','projection',area,x,grp.loc[x.key].to_numpy()


def assess_masks(units):
    report=[]
    for family,model,region,d,w in comparisons(units):
        np.testing.assert_allclose(w.sum(axis=0),[1,1])
        assert w.min()>=0 and np.isfinite(w).all()
        hi,lo=w.T@d.hidden_fraction.to_numpy()
        fn=chromosome_draws(d.chrom.to_numpy())
        totals=fn(w)
        assert totals.min()>0,(family,model,region,'empty resampled arm')
        draws=fn(w*d.hidden_fraction.to_numpy()[:,None])/totals
        assert np.isfinite(draws).all()
        delta=draws[:,0]-draws[:,1]
        report.append(dict(family=family,model=model,area=region,n=len(d),positive=(w.sum(axis=1)>0).sum(),
             upper_n=(w[:,0]>0).sum(),lower_n=(w[:,1]>0).sum(),ess_upper=1/(w[:,0]@w[:,0]),
             ess_lower=1/(w[:,1]@w[:,1]),upper=hi,lower=lo,difference=hi-lo,
             chr_low=np.quantile(delta,.025),chr_high=np.quantile(delta,.975)))
    summary=pd.DataFrame(report)
    print(summary[summary.model.isin(['primary_base','broad_base','projection','complete','within_gene','joint_loc','acquired'])].round(5).to_string(index=False))
    write(summary,TAB/'mask_weighted_hidden.tsv')


def score(y,d,w,draw):
    assert (w>=0).all() and np.isfinite(y).all()
    np.testing.assert_allclose(w.sum(axis=0),[1,1])
    # Count density before library-size scaling. Each width within an arm is evaluated separately.
    z=1000.*y/d.bp.to_numpy()[:,None]
    h,l=w.T@z
    if min(h.min(),l.min())<=0:
        raise ValueError(('empty subset',len(d)))
    out=np.log2(h/l)
    def bootstrap(q):
        mass=draw(q[:,None])
        assert mass.min()>0
        return draw(z*q[:,None])/mass
    b=np.log2(bootstrap(w[:,0])/bootstrap(w[:,1]))
    assert np.isfinite(out).all() and np.isfinite(b).all()
    return out,b,h,l


def compare_age(obs,boot,model):
    # Hold out the other P12 date when one was used in the original adjustment.
    n=len(obs)
    assert n in [8,16]
    adult=obs[-8:]
    z=boot[:,-8:]
    info=effect(adult,z)
    adult_boot=(z[:,4:]-z[:,:4]).mean(axis=1)
    estimates=dict(adult=info['estimate'],adult_low=info['low'],adult_high=info['high'],
             adult_chr_low=info['chr_low'],adult_chr_high=info['chr_high'],
             adult_min_cross=info['min_cross'],adult_max_cross=info['max_cross'])
    if n==16:
        selected=([2,3,6,7] if model=='primary_balance_A' else
                  [0,1,4,5] if model=='primary_balance_B' else np.arange(8))
        q=obs[selected]
        u=boot[:,selected]
        stats=age_effect([q,adult])
        np.testing.assert_allclose(estimates['adult'],stats['adult'])
        low,high=np.split(u,2,axis=1)
        early_boot=(high-low).mean(axis=1)
        estimates.update(stats)
        estimates['early_chr_low'],estimates['early_chr_high']=np.quantile(early_boot,[.025,.975])
        estimates['interaction_chr_low'],estimates['interaction_chr_high']=np.quantile(adult_boot-early_boot,[.025,.975])
    return estimates


def add_contrasts(estimates,scope,key,v):
    if scope=='pilot':
        return
    y={k:z for k,z in v.items() if k in SCALES}
    for second,first in COMPARISONS:
        delta,dist=[v[second][i]-v[first][i] for i in (0,1)]
        y[second+'_minus_'+first]=(delta,dist)
    for method,(obs,boot) in y.items():
        estimates.append(dict(**key,method=method,**compare_age(obs,boot,key['model'])))


def analyze(scope):
    units=read(TAB/'mask_units.tsv.gz')
    if scope=='masks':
        assess_masks(units)
        return
    samples,signals=matrix(scope)
    assert signals.shape==(len(units),len(MODES),len(samples))
    estimates=[];libraries=[];gene_terms={}
    for family,model,area,d,w in comparisons(units):
        draw=chromosome_draws(d.chrom.to_numpy())
        key=dict(family=family,model=model,area=area)
        v={};count={}
        for k in MODES:
            y=signals[d.index,MODES.index(k)]
            count[k]=w.T@(y/d.bp.to_numpy()[:,None])*1000.
            if k not in SCALES:
                continue
            obs,boot,h,l=score(y,d,w,draw)
            np.testing.assert_allclose(count[k],np.vstack([h,l]),atol=1e-9)
            v[k]=(obs,boot)
        np.testing.assert_allclose(count['hard'],count['lost']+count['same_coordinates']+count['changed_hard'])
        np.testing.assert_allclose(count['full'],count['gained']+count['same_coordinates']+count['changed_full'])
        for j,s in samples.iterrows():
            for k in MODES:
                h,l=count[k][:,j]
                libraries.append(dict(**key,method=k,run=s.run,stage=s.stage,condition=s.condition,rep=s.rep,
                   total=s.total,passed=s[k],high_per_kb=h,low_per_kb=l,
                   high_per_million_spots=1e6*h/s.total,low_per_million_spots=1e6*l/s.total,
                   ratio=v[k][0][j] if k in v else np.nan))
        add_contrasts(estimates,scope,key,v)
        if family=='gene':
            gene_terms[area]=v
    for area in ['tss','interior']:
        key=dict(family='gene',model='projection',area='local_minus_'+area)
        diff={k:tuple(a-b for a,b in zip(gene_terms['local'][k],gene_terms[area][k],strict=True)) for k in SCALES}
        add_contrasts(estimates,scope,key,diff)
    write(pd.DataFrame(libraries),TAB/f'mask_{scope}_samples.tsv.gz')
    if estimates:
        d=pd.DataFrame(estimates)
        keep=(d.model.isin(['primary_base','broad_base','complete','acquired','joint_loc','projection'])&
              d.method.isin(['full','hard','full_minus_hard']))
        print(d[keep].round(4).to_string(index=False))
        write(d,TAB/f'mask_{scope}_effects.tsv')


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('scope',choices=['masks',*SCOPES])
    analyze(cli.parse_args().scope)
