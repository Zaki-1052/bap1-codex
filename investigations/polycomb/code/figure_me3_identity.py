# investigations/polycomb/code/figure_me3_identity.py
"""Compare Fig. S5D me3 sources to all 16 H3K27me3 profiles and two earlier peak lists."""
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import spearmanr

from helpers import COLUMNS,LENGTHS,PATHS,TAB,hash_file,read,write
from anchors import HOLDOUT,clean
from age_interaction import ordered_tracks
from bin_tracks import grid
from coding_counts import roster
from me1_fingerprint import count50,fragments
from measure import binned_average,get_signal


def roster_check():
    arms=[]
    for lab,age in [('early','P12'),('adult','adult')]:
        s=roster(lab)
        check=read(TAB/f'fragment_identity_{lab}.tsv').sort_values('rho',ascending=False).drop_duplicates('key')
        s['track']=ordered_tracks(age)
        assert s.key.is_unique and s['track'].equals(check.set_index('key').loc[s.key].reset_index().track)
        s['group']=age+'_'+s.condition
        arms.append(s)
    t=pd.concat(arms,ignore_index=True)
    assert t.track.is_unique and t.key.is_unique and len(t)==16
    return t


def examine(a,y,meta,name,chrom,source):
    keep=a>0
    tot=keep.sum(axis=1)
    available=y>0
    logged=np.log1p(a)
    d=np.diff(logged,axis=0)
    ly=np.log1p(y)
    dy=np.diff(ly)
    rows=[]
    for j,row in enumerate(meta.itertuples(index=False)):
        pos=keep[:,j]
        private=pos&(tot==1)
        yes=int(np.sum(available&private))
        assert private.any()
        rows.append(dict(file=name,chrom=chrom,site_type=source,group=row.group,key=row.key,track=row.track,
                         age=row.age,n=len(y),pos=available.sum(),support=pos.sum(),
                         covered=np.sum(available&pos),absent_total=int(np.sum(available&(tot==0))),
                         n_private=private.sum(),n_private_detected=yes,rate=yes/private.sum(),
                         corr=np.corrcoef(ly,logged[:,j])[0,1],step=np.corrcoef(dy,d[:,j])[0,1]))
    return rows


def fit_mixture(a,y,meta,name,chrom):
    # A linear combination of plotted profiles must have no positive support
    # outside the union. Also assess the best combination without this restriction.
    records=[]
    for group,ids in meta.groupby('group').indices.items():
        x=a[:,ids].astype('f8')
        u=x>0
        b=y>0
        assert x.shape==(len(y),4)
        unseen=b&~u.any(axis=1)
        beta=np.linalg.solve(x.T@x,x.T@y)
        z=x@beta
        records.append(dict(file=name,chrom=chrom,group=group,n=len(y),positive=b.sum(),
               uncovered=unseen.sum(),extra=(~b&u.any(axis=1)).sum(),missing_fraction=unseen.sum()/b.sum(),
               r2=1.-np.sum((y-z)**2)/np.sum((y-y.mean())**2),
               first_step_r=np.corrcoef(np.diff(z),np.diff(y))[0,1],
               **{meta.track.iat[j]:t for j,t in zip(ids,beta,strict=True)}))
    return records


def historic():
    entry=read(TAB/'source_files.tsv')
    assert len(entry.columns)==4
    entry.columns=['key','path','size','sha256']
    tables=[]
    for source in ['normal_me3','P60_me3']:
        path=PATHS[source]
        assert hash_file(path)==entry[entry.key.eq(source)].sha256.item()
        d=read(path,header=None,names=[*COLUMNS,'integral','height','name'])
        d=clean(d[d.chrom.isin(HOLDOUT)])
        d=d[d.clean&(d.end-d.start).ge(400)].copy()
        d['density']=d.integral/(d.end-d.start)
        d['source']=source
        tables.append(d)
    return pd.concat(tables,ignore_index=True)


def run():
    s=roster_check()
    d=read(TAB/'figure_me3_input.tsv')
    for r in d.itertuples(index=False):
        assert hash_file(Path(r.path))==r.sha
    raw=fragments(s)
    by_lib=[];by_set=[]
    peaks=historic()
    for chrom in HOLDOUT:
        expected={}
        for r in d.itertuples(index=False):
            with pyBigWig.open(r.path) as bw:
                v,_,_=grid(bw,chrom)
            expected[r.group]=v.astype('f8')
        interval=peaks.chrom.eq(chrom)
        q=peaks[interval]
        def region(x):
            return binned_average(x,q.start.to_numpy(),q.end.to_numpy())
        for name,value in expected.items():
            peaks.loc[interval,'alias_'+name]=region(value)
        for source in ['plot','all','map30']:
            if source=='plot':
                a=np.column_stack([get_signal(chrom,k) for k in s.track])
                for j,col in enumerate(s.track):
                    peaks.loc[interval,col]=region(a[:,j])
            else:
                a=np.column_stack([count50(raw[k,chrom],source,LENGTHS[chrom]) for k in s.key])
            for name,value in expected.items():
                by_lib.extend(examine(a,value,s,name,chrom,source))
                if source=='plot':
                    by_set.extend(fit_mixture(a,value,s,name,chrom))
            print('measured',source,chrom,flush=True)
    v=pd.DataFrame(by_lib)
    p=pd.DataFrame(by_set)
    write(v,TAB/'figure_me3_identity_native.tsv')
    write(p,TAB/'figure_me3_identity_mixture.tsv')
    checks=[]
    for tag,subset in peaks.groupby('source'):
        for lab in ['alias_ctrl','alias_mut',*s.track]:
            checks.append(dict(source=tag,sample=lab,n=len(subset),
                            rho=spearmanr(subset.density,subset[lab]).statistic,
                            rho_height=spearmanr(subset.height,subset[lab]).statistic))
    comp=pd.DataFrame(checks)
    write(comp,TAB/'figure_me3_identity_normal.tsv')
    means=v.groupby(['file','site_type','key'])[['rate','corr','step']].mean().reset_index()
    print(means.sort_values('step').groupby(['file','site_type']).tail(2).round(5).to_string(index=False))
    print(p.groupby(['file','group'])[['missing_fraction','r2','first_step_r']].mean().round(6).to_string())
    print(comp.sort_values('rho').groupby('source').tail(5).round(4).to_string(index=False))


if __name__=='__main__':
    run()

