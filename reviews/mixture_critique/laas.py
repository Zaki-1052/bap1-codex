# reviews/mixture_critique/laas.py
"""Maturation profiles on the exact target CpGs, with source and depth sensitivities."""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd

from measurements import (ACQ,PRIOR,RAW,OUT,SEVEN,TWELVE,SCREENS,read,save,check,ids,
                           site_data,pools_by_type,per_window,rates)
from map_tracks import AGES,MAPPED
from heldout import BOOT
from adversarial import solve_odds
EXTRA=['he7','he79','nanopore']
DNA=['ctrl','mut','P12','P12mut']


def alignment():
    meta=read(OUT/'mapped_files.tsv').set_index('chrom')
    rows=[]; outside=[]; records=[]
    for h in read(PRIOR/'common.tsv').itertuples():
        c=h.chrom
        p=MAPPED/f'{c}.npz'
        check(p,meta.at[c,'sha256'])
        with np.load(p) as z, np.load(RAW/'selected'/p.name) as s:
            assert z['ages'].tolist()==AGES
            ix=s['grid']
            np.testing.assert_array_equal(s['pos'],z['pos10'][ix])
            m=z['counts'][ix]
            orientation=z['strand'][ix]
            assert (orientation==0).sum()==(z['pos39'][ix]<0).sum() and np.all(m[orientation==0]==0)
            rows.append(m)
            records.append(dict(chrom=c,n=len(ix),mapped=(orientation!=0).sum(),inverted=(orientation<0).sum(),
                         with_one=(m[:,:,1].min(1)>0).sum(),with_five=(m[:,:,1].min(1)>=5).sum(),
                         with_ten=(m[:,:,1].min(1)>=10).sum(),extreme_depth=(m[:,:,1].max(1)>100).sum()))
            # Alternate references from the earlier lab analysis. Each He age has two mice,
            # and nanopore has two normal mice, each with two technical recordings.
            he=s['he'][:,::2].astype(float).reshape(len(ix),2,2).mean(2)
            he[(s['depth'][:,::2].min(1)<3)|~s['exact']]=np.nan
            a=s['nano'].reshape(len(ix),2,2,2,7).sum(axis=2,dtype='i8')
            count=a[:,:,:,:3].sum(3)
            passing=s['nano_main']
            assert count[passing].min()>=10
            nano=np.full(len(ix),np.nan)
            nano[passing]=(100*a[passing,:,:,:2].sum(3)/count[passing]).mean((1,2))
            outside.append(np.column_stack([he,nano]))
    save(records,'laas_alignment.tsv')
    return np.concatenate(rows),np.concatenate(outside)


def memberships(q):
    order=read(OUT/'ranks.tsv.gz')
    masks={}
    for screen in SCREENS:
        f=order[order.screen==int(screen)]
        i=q.set_index(['chrom','start']).index.get_indexer(f.set_index(['chrom','start']).index)
        assert np.all(i>=0)
        assert np.all(q['gain'+screen].values[i])
        assert np.all(q.arm.values[i]==f.arm.values)
        for arm in ['A','B']:
            use=np.where(f.arm.values==arm)[0]
            np.testing.assert_array_equal(f['rank'].values[use],np.arange(1,len(use)+1))
            for top in [100,10]:
                masks[screen,arm,top]=i[use[:int(np.ceil(len(use)*top/100))]]
    return masks


def panels(names,mat,windows,elig,lib,tiles):
    refs=names[4:]
    results=[]; levels=[]; sums=[]
    for pct in [100,10]:
        stack=[]; sizes=[]
        for screen in SCREENS:
            columns=[]
            for t in ['adult','P12']:
                batch=3-int(screen[int(t=='adult')])
                for genotype in ['control','mutant']:
                    indices=ids(lib,t,batch,genotype)
                    columns.append(mat[:,indices].mean(1))
            z=np.column_stack([*columns,mat[:,16:]])
            assert z.shape[1]==len(names)
            pair=[]
            for arm in ['A','B']:
                take=tiles[screen,arm,pct]
                keep=take[elig[take]>0]
                if not len(keep):raise ValueError(('No shared support',names,screen,arm,pct))
                source=z[keep]
                assert np.isfinite(source).all()
                sizes.append((arm,len(keep)))
                chrom=windows.chrom.values[keep]-1
                data=np.column_stack([np.ones(len(source)),source])
                summary=np.vstack([np.bincount(chrom,weights=y,minlength=19) for y in data.T]).T
                draws=BOOT@summary
                if draws[:,0].min()==0:
                    raise ValueError(('Empty resample',screen,pct,arm,len(keep)))
                values=draws[:,1:]/draws[:,:1]
                np.testing.assert_allclose(values[0],source.mean(0),atol=1e-8)
                pair.append(values)
                mean=dict(zip(names,values[0]))
                for label,age,genotype in [('adult_C','adult','control'),('adult_M','adult','mutant'),
                                            ('P12_C','P12','control'),('P12_M','P12','mutant')]:
                    stratum=ids(lib,age,3-int(screen[int(age=='adult')]),genotype)
                    for sex,col in zip(['F','M'],stratum):
                        mean[label+'_'+sex]=mat[keep,col].mean()
                levels.append(dict(pct=pct,screen=screen,arm=arm,windows=len(keep),dyads=elig[keep].sum(),
                                   candidates=len(take),**mean))
                for j,rec in enumerate(summary):
                    sums.append(dict(pct=pct,screen=screen,arm=arm,chrom=j+1,n=rec[0],**dict(zip(names,rec[1:]))))
            stack.append(pair)
        arr=np.stack(stack)
        a,b=arr.mean(0)
        diff=a-b
        small={label:min(n for arm,n in sizes if arm==label) for label in ['A','B']}
        deltaA=a[:,1]-a[:,0]; deltaB=b[:,1]-b[:,0]
        target=deltaB-deltaA
        tests={'delta_A':deltaA,'delta_B':deltaB,'contrast':target}
        for k,key in enumerate(names):
            tests[key+'_A']=a[:,k];tests[key+'_B']=b[:,k];tests[key+'_D']=diff[:,k]
        for start,stop in [('P7','P21'),('P7','Granule'),('P21','Granule'),('P12','Granule'),
                           ('P12','ctrl'),('P7','ctrl'),('P21','ctrl')]:
            if stop not in names: continue
            src=names.index(start);end=names.index(stop)
            for key,u in [('A',a),('B',b),('D',diff)]:
                tests[f'{start}_minus_{stop}_{key}']=u[:,src]-u[:,end]
        groups={'stages':['P7','P21','P12','ctrl']}
        mature=[k for k in refs if k in TWELVE]
        if mature:
            groups['mature']=mature
            groups['with_stages']=[*mature,*AGES]
            groups['all_known']=[*refs,'P12']
        for group,ref in groups.items():
            idx=[names.index(t) for t in ref]
            source=diff[:,idx]
            span=np.ptp(source,axis=1)
            tests[group+'_range']=span
            tests[group+'_gap']=target-span
            free=np.ptp((arr[:,0]-arr[:,1])[:,:,idx],axis=2)
            tests[group+'_gap_free_split']=target-free.mean(0)
            tests[group+'_gap_free_panel']=target-np.ptp(a[:,idx],axis=1)-np.ptp(b[:,idx],axis=1)
            if group=='all_known':
                m=np.stack([a[0,idx],b[0,idx]],axis=1)
                needed=solve_odds(m,target[0])
            else:needed=None
            if group=='mature' and len(mature)==7 and 'he7' not in refs:
                assert np.all((a[:,idx]>=0)&(a[:,idx]<=100))
            results.append(dict(pct=pct,n_A=small['A'],n_B=small['B'],term=group+'_range_extrema',
                                value=span[0],hi_type=ref[np.argmax(source[0])],lo_type=ref[np.argmin(source[0])],
                                odds_for_target=needed))
        for field,v in tests.items():
            lo,hi=np.quantile(v[1:],[.025,.975])
            results.append(dict(pct=pct,n_A=small['A'],n_B=small['B'],term=field,value=v[0],low=lo,high=hi))
    return results,levels,sums


def main():
    q,lib,index,y,_,_,_=site_data()
    atlas,_=pools_by_type(index)
    counts,other=alignment()
    assert counts.shape==(len(index),2,2)
    bs=rates(counts)
    depth=counts[:,:,1]
    available=memberships(q)
    out=[[],[],[]]
    for n,public,criterion in [(k,False,s) for k in [0,7,12] for s in ['one','five','ten','five100']]+[(7,True,'five')]:
        extra=EXTRA if public else []
        names=DNA+AGES+TWELVE[:n]+extra
        values=np.column_stack([y,bs,atlas[:,:n],other[:,:len(extra)]])
        minimum={'one':1,'five':5,'ten':10,'five100':5}[criterion]
        retained=(depth.min(1)>=minimum)&np.isfinite(values).all(axis=1)
        if criterion=='five100':retained&=depth.max(1)<=100
        supported,means=per_window(index,values,retained)
        tags=dict(mature=n,additional=public,coverage=criterion)
        print(tags,'dyads',int(retained.sum()),flush=True)
        for target,records in zip(out,panels(names,means,q,supported,lib,available)):
            target.extend([{**tags,**k} for k in records])
    report=save(out[0],'laas_summary.tsv')
    save(out[1],'laas_levels.tsv')
    save(out[2],'laas_chromosome_sums.tsv.gz')
    for pct in [100,10]:
        rows=report[(report.coverage=='five')&(report.pct==pct)]
        print(pct,rows.pivot(index='term',columns=['mature','additional'],values='value').round(2).to_string())
    print(report[report.term.isin(['all_known_range_extrema','all_known_gap'])].round(3).to_string(index=False))


if __name__=='__main__':main()
