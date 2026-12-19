# reviews/mixture_critique/depth.py
"""Quantify read-recovery differences and model technical explanations."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

from measurements import (ACQ,PRIOR,OUT,RAW,SCREENS,arms,laboratory,read,save,ids,check)


def tile_measures():
    q=arms()
    tags=q.arm.isin(['A','B'])&q[['gain'+s for s in SCREENS]].any(axis=1)
    lib=laboratory()
    sums=np.zeros(16)
    all_cg=0
    parts=[]
    checks=[]
    for meta in read(ACQ/'tiles.tsv').itertuples():
        path=Path(os.environ['WORK'])/'retained/acquisition/tiles'/(meta.chrom+'.parquet')
        check(path,meta.sha256)
        columns=[f'{a}{j}' for a in ['cov','total','pooled'] for j in range(16)]
        x=pd.read_parquet(path,columns=['start','n','n5','clean','wide',*columns],use_threads=False)
        primary=(x.n>=5)&x.clean
        all_cg+=x.n[primary].sum()
        sums+=x.loc[primary,columns[:16]].sum().values
        dat=q[q.chrom==int(meta.chrom[3:])]
        pos=dat.start.to_numpy()
        dest=x.start.searchsorted(pos)
        np.testing.assert_array_equal(x.start.values[dest],pos)
        assert x.wide.values[dest].all()
        np.testing.assert_array_equal(x.n.values[dest],dat.n)
        # Independent signal and exact threshold checks at all candidate windows.
        with np.load(RAW/'selected'/f'{meta.chrom}.npz') as f:
            lab=f['lab']
            starts=np.r_[0,dat.n.cumsum().values[:-1]]
            den=lab[:,:,4].astype('i8')
            numerator=np.rint(lab[:,:,0].astype(float)*den/100)
            profile=np.add.reduceat(100*numerator/den,starts,axis=0)/dat.n.values[:,None]
            depths=np.add.reduceat(den,starts,axis=0)
            reads=np.add.reduceat(numerator,starts,axis=0)
        np.testing.assert_array_equal(depths,x[columns[:16]].to_numpy()[dest])
        target=x[columns[16:32]].to_numpy()[dest]
        np.testing.assert_allclose(target,profile,atol=5e-6,rtol=0)
        np.testing.assert_allclose(x[columns[32:]].to_numpy()[dest],100*reads/depths,atol=5e-6,rtol=0)
        for s in SCREENS:
            y=ids(lib,'P12',int(s[0]),'control')
            a=ids(lib,'adult',int(s[1]),'control')
            change=target[:,a].astype(float).mean(1)-target[:,y].astype(float).mean(1)
            exact=profile[:,a].mean(1)-profile[:,y].mean(1)
            np.testing.assert_array_equal(change>=20,dat['gain'+s].to_numpy())
            for k in np.flatnonzero((change>=20)!=(exact>=20)):
                checks.append(dict(chrom=meta.chrom,start=pos[k],screen=s,arm=dat.arm.values[k],
                                   original=change[k],double=exact[k],used=change[k]>=20))
        keep=tags[dat.index].to_numpy()
        offsets=dest[keep]
        result=dat[keep][['chrom','start','n']].copy()
        result['deep']=x.n5.values[offsets]==result.n
        allowed=x.clean.to_numpy().copy()
        allowed[offsets]=False
        sizes=x.n.to_numpy()
        cov=x[columns[:16]].to_numpy()/sizes[:,None]
        fields={}
        for label,values in [('center',cov[offsets]),('fraction',profile[keep]),
                            ('molecules',reads[keep]/result.n.to_numpy()[:,None])]:
            fields.update({label+str(i):values[:,i] for i in range(16)})
        for label,shifts in [('near',[1,2,3]),('far',list(range(4,11)))]:
            shift=500*np.array([*shifts,*[-j for j in shifts]])
            locations=result.start.to_numpy()[:,None]+shift[None,:]
            match=np.minimum(x.start.searchsorted(locations),len(x)-1)
            valid=(x.start.to_numpy()[match]==locations)&allowed[match]
            n=valid.sum(1)
            full=np.where(valid[:,:,None],cov[match],0).sum(1)
            avg=np.divide(full,n[:,None],out=np.full_like(full,np.nan),where=n[:,None]>0)
            fields.update({label+str(i):avg[:,i] for i in range(16)})
        parts.append(pd.concat([result.reset_index(drop=True),pd.DataFrame(fields)],axis=1))
        print(meta.chrom,'checked tile values and flanking depths',len(result))
    print('Threshold discrepancies',checks)
    save(checks,'threshold.tsv')
    lib['normalization']=sums/all_cg
    save(lib,'global_depth.tsv')
    return lib,pd.concat(parts,ignore_index=True)


def summarize(lib,x):
    order=read(OUT/'ranks.tsv.gz').merge(x,on=['chrom','start'],how='left',validate='m:1')
    assert order.center0.notna().all()
    baseline=read(OUT/'pools.tsv')
    records=[]; summary=[]
    for (s,part) in order.groupby('screen'):
        for age in ['adult','P12']:
            b=3-int(str(s)[int(age=='adult')])
            c,m=[ids(lib,age,b,g) for g in ['control','mutant']]
            for j,k in zip(c,m):
                norm=lib.at[k,'normalization']/lib.at[j,'normalization']
                for pct in [100,10]:
                    v=part[part['rank']<=np.ceil(pct*part['total']/100)]
                    depth_ratio=v[f'center{k}']/v[f'center{j}']/norm
                    for name,subset in [('all',v),('min5',v[v.deep]),
                          ('stable_depth',v[depth_ratio.between(.9,1.1)])]:
                        tags=dict(screen=s,age=age,batch=b,sex=lib.at[j,'sex'],pct=pct,group=name)
                        comparisons=[]
                        for panel,t in subset.groupby('arm',sort=True):
                            p=t[f'fraction{j}'].mean()
                            q=t[f'fraction{k}'].mean()
                            extras={}
                            for location in ['center','near','far']:
                                cols=[location+str(i) for i in [j,k]]
                                use=t[cols].dropna()
                                dep=use.mean(axis=0).to_numpy()
                                extras[location+'_n']=len(use)
                                extras[location+'_ratio']=dep[1]/dep[0]/norm
                            def rates(i):
                                n=t[f'center{i}'].mean()
                                met=t[f'molecules{i}'].mean()
                                return n,met,n-met
                            ctrl=rates(j)
                            mut=rates(k)
                            if pct==100 and name=='all':
                                a=baseline[(baseline.spec=='all_lab')&(baseline.screen==s)&(baseline.age==age)&
                                         (baseline.arm==panel)&(baseline.sex==lib.at[j,'sex'])]
                                np.testing.assert_allclose([p,q,ctrl[0],mut[0]],a[['ctrl','mut','depth_ctrl','depth_mut']].iloc[0],
                                                          atol=1e-7,rtol=0)
                            r=dict(**tags,arm=panel,n=len(t),ctrl=p,mut=q,delta=q-p,
                                   ratio_m=mut[1]/ctrl[1]/norm,ratio_u=mut[2]/ctrl[2]/norm,
                                   ctrl_m=ctrl[1],mut_m=mut[1],ctrl_u=ctrl[2],mut_u=mut[2],
                                   odds_shift=(q/(100-q))/(p/(100-p)),**extras)
                            records.append(r);comparisons.append(r)
                        a,u=comparisons
                        assert a['arm']=='A' and u['arm']=='B'
                        ratios=np.array([a['ratio_m'],a['ratio_u'],u['ratio_m'],u['ratio_u']])
                        retained=ratios/ratios.max()
                        summary.append(dict(**tags,n_A=a['n'],n_B=u['n'],contrast=u['delta']-a['delta'],
                            odds_fall_A=1/a['odds_shift'],odds_rise_B=u['odds_shift'],
                            unaffected_ratio=a['ratio_u']/u['ratio_m'],
                            size_factor=ratios.max(),A_m=retained[0],A_u=retained[1],
                            B_m=retained[2],B_u=retained[3],
                            **{l:a[l+'_ratio']/u[l+'_ratio'] for l in ['center','near','far']}))
    save(records,'depth_by_pool.tsv')
    result=save(summary,'depth_contrasts.tsv')
    print(result.groupby(['age','pct','group'])[['contrast','center','near','far','unaffected_ratio',
                'odds_fall_A','odds_rise_B','A_m','A_u','B_m','B_u']].mean().round(3).to_string())
    print(result[(result.group=='all')&(result.pct==100)].round(3).to_string(index=False))


if __name__=='__main__':summarize(*tile_measures())
