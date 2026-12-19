# investigations/polycomb/code/me1_fingerprint.py
"""Identify the two single H3K27me1 files by sample-specific support on their native 50 bp grid."""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import spearmanr

from anchors import HOLDOUT,read_panel
from coding_counts import roster
from helpers import LIB,LENGTHS,S,TAB,hash_file,read,tracknames,write
from me1_sides import raw_centers
from measure import get_signal

NOMINATION={'ctrl':'SRR37101540','mut':'SRR37101537'}


def validate(s):
    prior=read(TAB/'fragment_identity_me1.tsv')
    meta=read(TAB/'fragment_depth_me1.tsv').set_index('key')
    out=[]
    for gt,k in NOMINATION.items():
        sample=s[s.key.eq(k)]
        assert sample.condition.item()==gt
        track=tracknames('k27me1',gt)
        assert len(track)==1
        choice=prior[prior.track.eq(track[0])].sort_values('rho',ascending=False)
        assert len(choice)==8 and choice.key.iat[0]==k
        entry=LIB[LIB.track.eq(track[0])].iloc[0]
        path=Path(entry.path)
        with h5py.File(S/(track[0]+'.h5'),'r') as h:
            assert h.attrs['sha256']==hash_file(path)
        with pyBigWig.open(str(path)) as bw:
            for chrom in HOLDOUT:
                z=get_signal(chrom,track[0])
                start=LENGTHS[chrom]//100*50
                a=bw.stats(chrom,start,start+50000,nBins=1000,exact=True,type='mean')
                np.testing.assert_allclose(z[start//50:start//50+1000],a,atol=1.e-6)
        out.append(dict(track=track[0],path=path,nomination=k,age=sample.age.item(),collection=sample.collection.item(),
                        assigned_rep=sample.rep.item(),existing_rho=choice.rho.iat[0],next_rho=choice.rho.iat[1]))
    write(pd.DataFrame(out),TAB/'me1_proxy_candidates.tsv')
    assert (meta.loc[s.key,'source'].to_numpy()==s.sha256.to_numpy()).all()


def fragments(samples):
    chromosomes=[int(c[3:]) for c in HOLDOUT]
    store={}
    for row in samples.itertuples(index=False):
        assert hash_file(row.path)==row.sha256
        v=pd.read_parquet(row.path,columns=['ch','left','span','mapq'],filters=[('ch','in',chromosomes)],use_threads=False)
        assert set(v.ch.unique())==set(chromosomes) and v.ch.is_monotonic_increasing
        assert v.span.min()>0
        for chrom,part in v.groupby('ch'):
            k='chr'+str(chrom)
            a=part.left.to_numpy(dtype='i8')
            b=a+part.span.to_numpy(dtype='i8')
            assert np.max(b)<=LENGTHS[k]
            store[row.key,k]=(a,b,part.mapq.to_numpy(dtype='i4'))
        print(row.key,row.age,row.condition,row.rep,len(v),'fragments on five autosomes',flush=True)
    return store


def count50(values,mode,length):
    a,b,q=values
    if mode=='map30':
        keep=q>=30
        a=a[keep];b=b[keep]
    else:
        assert mode=='all'
    # One count per proper pair and 50 bp bin touched by its outer span. The
    # original track may use a different convention. Directly check selected bins.
    n=(length+49)//50
    delta=np.bincount(a//50,minlength=n+1)-np.bincount((b-1)//50+1,minlength=n+1)
    cover=delta.cumsum()
    assert cover.min()>=0 and cover[-1]==0
    for i in [n//4,n//2,3*n//4]:
        assert cover[i]==np.sum((a<(i+1)*50)&(b>i*50))
    return cover[:-1].astype('i4')


def rcor(x,y):
    x=np.asarray(x,'f8')
    y=np.asarray(y,'f8')
    a=x-x.mean();b=y-y.mean()
    denom=np.sqrt((a@a)*(b@b))
    assert denom>0
    return (a@b)/denom


def run_native(s):
    observed=fragments(s)
    rows=[];metrics=[]
    for c in HOLDOUT:
        for mode in ['all','map30']:
            a=np.column_stack([count50(observed[k,c],mode,LENGTHS[c]) for k in s.key])
            detected=a>0
            total=detected.sum(axis=1)
            logged=np.log1p(a)
            for gt,assigned in NOMINATION.items():
                p=get_signal(c,tracknames('k27me1',gt)[0]).astype('f8')
                assert len(p)==len(a) and np.all(p>=0)
                pos=p>0
                lp=np.log1p(p)
                tm=np.diff(lp)
                for i,key in enumerate(s.key):
                    own=detected[:,i]
                    unique=own&(total==1)
                    yes=np.sum(pos&own)
                    denom=np.sum(unique)
                    missed=np.sum(pos&~own)
                    private=np.sum(pos&unique)
                    keep=s.condition.eq(s.condition.iat[i]).to_numpy()
                    others=logged[:,keep].mean(axis=1)
                    # Differences from a neighboring tile and from other
                    # profiles in the same genotype isolate a sample signature.
                    m=logged[:,i]
                    rows.append(dict(assay=gt,candidate=key,nominated=key==assigned,match_genotype=s.condition.iat[i]==gt,
                           mode=mode,chrom=c,n=len(p),proxy_positive=pos.sum(),fragment_positive=own.sum(),
                           exclusive=denom,exclusive_positive=private,exclusive_rate=private/denom,
                           positive_covered=yes,positive_uncovered=missed,coverage_fraction=yes/pos.sum(),
                           rho_level=rcor(lp,m),rho_step=rcor(tm,np.diff(m)),rho_residual=rcor(lp,m-others)))
                metrics.append(dict(assay=gt,mode=mode,chrom=c,n_bins=len(p),empty=np.sum(total==0),
                    positive_no_raw=np.sum(pos&(total==0)),private=np.sum(total==1),
                    positive_private=np.sum(pos&(total==1)),detected=pos.sum()))
            print('measured',c,mode,len(a),flush=True)
    df=pd.DataFrame(rows)
    write(df,TAB/'me1_proxy_grid.tsv')
    write(pd.DataFrame(metrics),TAB/'me1_proxy_grid_qc.tsv')
    group=df.groupby(['assay','candidate','nominated','match_genotype','mode'])
    totals=group[['n','proxy_positive','fragment_positive','exclusive','exclusive_positive','positive_covered',
                  'positive_uncovered']].sum()
    totals['exclusive_rate']=totals.exclusive_positive/totals.exclusive
    totals['covered_rate']=totals.positive_covered/totals.proxy_positive
    summary=totals.join(group[['rho_level','rho_step','rho_residual']].mean()).reset_index()
    write(summary,TAB/'me1_proxy_summary.tsv')
    print(summary.query("mode=='all'")[['assay','candidate','nominated','exclusive','exclusive_positive','exclusive_rate',
          'covered_rate','rho_level','rho_step','rho_residual']].round(4).to_string(index=False))


def compare_at_sites(s):
    d=read_panel('ub','local','all')
    targets=read(TAB/'joint_sites_all.tsv.gz')
    assert targets.landmark.nunique()==len(targets)==4752 and targets.landmark.isin(d.landmark).all()
    out=[];example=[]
    for kind in ['all','map30','unique']:
        counts,depth=raw_centers(d,s,kind)
        y=np.log2(counts*1.e6/depth[None,:]+.25)
        c,m=np.split(y,2,axis=1)
        assert s.key.iat[2]==NOMINATION['ctrl'] and s.key.iat[4]==NOMINATION['mut']
        # This is a change-of-basis identity for measured log profiles.
        # The collection term includes age, sample, preparation and possible sex differences.
        values={'candidate_pair':m[:,0]-c[:,2], 'opposite_pair':m[:,2]-c[:,0],
                'same_pairs':.5*(m[:,0]-c[:,0]+m[:,2]-c[:,2]),
                'date_component':.5*(c[:,0]-c[:,2]+m[:,0]-m[:,2]),
                'other_pairs':.5*(m[:,1]-c[:,1]+m[:,3]-c[:,3]),
                'other_date':.5*(c[:,1]-c[:,3]+m[:,1]-m[:,3]),
                'each_P63':(m[:,:2]-c[:,:2]).mean(axis=1),
                'each_P78':(m[:,2:]-c[:,2:]).mean(axis=1),
                'full_panel':(m-c).mean(axis=1)}
        np.testing.assert_allclose(values['same_pairs']+values['date_component'],values['candidate_pair'],atol=1.e-8)
        z=d.k27me1_d.to_numpy()
        primary=d.landmark.isin(targets.landmark).to_numpy()
        for label,ix in [('all',np.ones(len(d),bool)),('active_gains',primary),('held',primary&d.held.to_numpy())]:
            for name,a in values.items():
                use=ix&((a>0)|(a<0))&((z>0)|(z<0))
                agree=z[use]*a[use]>0
                out.append(dict(mode=kind,population=label,measure=name,n=ix.sum(),sign_n=use.sum(),
                               agree=agree.sum(),n_opposite=(~agree).sum(),fraction=agree.mean(),
                               mean=a[ix].mean(),proxy_mean=z[ix].mean(),median=np.median(a[ix]),
                               proxy_median=np.median(z[ix]),std=a[ix].std(),rho=spearmanr(a[ix],z[ix]).statistic,
                               r=rcor(a[ix],z[ix])))
        if kind=='map30':
            example=pd.concat([d[['landmark','chrom','center','k27me1_d','held']].assign(primary=primary),
                               pd.DataFrame(values)],axis=1)
    table=pd.DataFrame(out)
    write(table,TAB/'me1_proxy_effects.tsv')
    write(example,TAB/'me1_proxy_sites.tsv.gz')
    print(table.query("mode=='map30' and population=='active_gains'")[
          ['measure','n','sign_n','agree','fraction','mean','proxy_mean','std','rho','r']].round(4).to_string(index=False))


if __name__=='__main__':
    x=roster('me1')
    validate(x)
    run_native(x)
    compare_at_sites(x)
