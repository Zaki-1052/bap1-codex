# investigations/polycomb/code/mask_subset.py
"""Closeout of the paired-reference study on the first complete P12 collection and all adults.

The later P12 profile has no processed mutant from that collection. Its
source is verified separately, and it does not enter any age comparison.
"""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from k36_metrics import observation
from k36_side_visibility import SEED,TRIALS,WIDTH,summaries,trials,difference
from mask_quantify import PANEL,source,position
from side_evidence import chromosome_draws


def windows():
    t=read(TAB/'mask_windows.tsv.gz')
    a=read(TAB/'methyl_keys_main.tsv')
    b=read(TAB/'side_measures.tsv.gz')
    assert len(a)==4752 and len(b)==4437
    center=t[t.panel=='summit'].set_index('key',verify_integrity=True).loc[a.landmark]
    np.testing.assert_array_equal(center[['chrom','start','end']],a[['chrom','start','end']])
    pieces=[center.reset_index().rename(columns={'landmark':'key'})]
    for area in ['inner','near','outer']:
        for side in ['left','right']:
            z=t[(t.panel==side)&(t.region==area)].set_index('key',verify_integrity=True).loc[b.landmark]
            np.testing.assert_array_equal(z.chrom,b.chrom)
            pieces.append(z.reset_index().rename(columns={'landmark':'key'}))
    regions=pd.concat(pieces,ignore_index=True)
    assert len(regions)==len(a)+6*len(b) and regions.key.notna().all()
    return regions


def quantify(names,meta,areas):
    # A sorted one-dimensional chromosome-and-position key gives the
    # same half-open interval count for every window, including overlaps.
    offset=areas.chrom.str.removeprefix('chr').astype('i8').to_numpy()*WIDTH
    start=offset+areas.start.to_numpy()
    stop=offset+areas.end.to_numpy()
    observed={k:np.zeros((len(areas),len(meta)),dtype='i4') for k in ['hard','full']}
    depth=int(names[['hard','full']].min().min())
    repeats={k:np.empty((len(areas),len(meta),TRIALS),dtype='i4') for k in observed}
    quality=[]
    for i,r in enumerate(meta.itertuples(index=False)):
        path,proof=source(r)
        t=pd.read_parquet(path,use_threads=False)
        assert len(t)==proof['posttrim']
        for j,label in enumerate(['hard','full']):
            table=position(t,label)
            x=table[table.outcome==5]
            u=np.sort(x.ch.to_numpy(dtype='i8')*WIDTH+x.mid.to_numpy())
            assert len(u)==names.at[i,label]==proof[label+'_high']
            a,b=np.searchsorted(u,start),np.searchsorted(u,stop)
            observed[label][:,i]=b-a
            for trial in range(TRIALS):
                rng=np.random.default_rng([SEED,int(r.run_accession[3:]),j,trial])
                used=rng.choice(len(u),depth,replace=False,shuffle=False)
                counts=np.zeros(len(u)+1,dtype='i4')
                counts[used+1]=1
                np.cumsum(counts,out=counts)
                signal=counts[b]-counts[a]
                assert counts[-1]==depth and np.all(signal>=0) and np.all(signal<=b-a)
                if trial==0:
                    direct=np.sort(u[used])
                    np.testing.assert_array_equal(signal,np.searchsorted(direct,stop)-np.searchsorted(direct,start))
                if depth==len(u):
                    np.testing.assert_array_equal(signal,b-a)
                repeats[label][:,i,trial]=signal
                quality.append(dict(key=r.run_accession,stage=r.stage,reference=label,selected=proof['selected'],
                          passed=len(u),trial=trial,used=depth,counts=signal.sum(),zero=(signal==0).sum(),
                          direct_check=trial==0))
        print('Verified',r.run_accession,r.label,'both references and',TRIALS,'depth trials',depth,flush=True)
    write(pd.DataFrame(quality),TAB/'mask_subset_trials.tsv')
    table=areas.copy()
    for name,y in observed.items():
        for i,k in enumerate(meta.key):
            table[k+'_'+name]=y[:,i]
    write(table,TAB/'mask_subset_counts.tsv.gz')
    return observed,repeats


def weights(area,areas):
    selection='center' if area=='center' else 'flanks'
    q=read(TAB/f'k36_metrics_{selection}_weights.tsv.gz')
    sub=q[(q.population=='all')&(q.driver==q.baseline)&(q.region==area)]
    key=['upper','lower'] if area=='center' else ['left','right']
    idx=[]
    for position0 in (['summit'] if area=='center' else ['left','right']):
        pos=areas[areas.panel==position0]
        if area!='center':
            pos=pos[pos.region==area]
        idx.append(pos.index.to_numpy())
    elements=areas.iloc[idx[0]]
    draws=chromosome_draws(elements.chrom.to_numpy())
    for marker in ['usual','rank']:
        p=sub[sub.driver==marker].set_index('landmark',verify_integrity=True).loc[elements.key]
        w=p[key].to_numpy()
        assert w.min()>=0 and np.isfinite(w).all()
        yield marker,idx,w,draws


def compare(meta,areas,raw,thin):
    records=[];samples=[]
    old=read(TAB/'mask_adult_effects.tsv')
    for area in ['center','inner','near','outer']:
        observed={}
        for marker,ids,w,fn in weights(area,areas):
            for ref in ['hard','full']:
                m=[raw[ref][i].astype('f8') for i in ids]
                measured=observation(w,m,fn)
                if area=='center':
                    z=thin[ref][ids[0]]
                    a,b=w.T
                    draws={'ratio':np.log2(np.einsum('i,ijk->jk',a,z)/np.einsum('i,ijk->jk',b,z))}
                else:
                    draws=trials(w,*[thin[ref][idx] for idx in ids])
                    one=trials(w,*[q[:,:,None] for q in m])
                    for key in one:
                        np.testing.assert_allclose(one[key][:,0],measured[key][0],atol=1.e-8)
                for name,tr in draws.items():
                    v,boot=measured[name]
                    observed[name,ref,marker,'recorded']=(v[:,None],boot)
                    observed[name,ref,marker,'equal_depth']=(tr,None)
        for metric in ['ratio'] if area=='center' else ['ratio','share','ordering']:
            for level in ['recorded','equal_depth']:
                for ref in ['hard','full']:
                    observed[metric,ref,'rank_minus_usual',level]=difference(
                        observed[metric,ref,'rank',level],observed[metric,ref,'usual',level])
                for k in ['rank','usual','rank_minus_usual']:
                    observed[metric,'full_minus_hard',k,level]=difference(
                        observed[metric,'full',k,level],observed[metric,'hard',k,level])
            for ref in ['hard','full']:
                for k in ['rank','usual']:
                    observed[metric,ref,k,'thin_minus_recorded']=difference(
                        observed[metric,ref,k,'equal_depth'],observed[metric,ref,k,'recorded'])
        for (method,ref,driver,level),v in observed.items():
            key=dict(region=area,measurement=method,reference=ref,driver=driver,depth=level)
            report,values=summaries(v,meta,key)
            if driver=='usual' and method=='ratio' and level=='recorded' and ref in ['hard','full']:
                target='primary_base' if area=='center' else 'complete'
                saved=old[(old.area==area)&(old.model==target)&(old.method==ref)].adult.item()
                np.testing.assert_allclose(report[1]['estimate'],saved,atol=1.e-8)
            records.extend(report)
            samples.extend(values)
        print('Assessed',area,'estimands',len(records),flush=True)
    d=pd.DataFrame(records)
    write(d,TAB/'mask_subset_effects.tsv')
    write(pd.concat(samples,ignore_index=True),TAB/'mask_subset_samples.tsv.gz')
    print(d[(d.age=='adult_minus_early')&(d.reference!='full_minus_hard')&
          (d.driver!='rank_minus_usual')&(d.depth!='thin_minus_recorded')&(d.measurement=='ratio')][
         ['region','driver','reference','depth','estimate','low','high','trial_min','trial_max']].round(4).to_string(index=False))


def main(n):
    samples=read(PANEL).iloc[:n].copy()
    checks=[]
    for i,r in enumerate(samples.itertuples(index=False)):
        _,proof=source(r)
        assert proof['label']==r.label and proof['stage']==r.stage and proof['selected']==2000000
        checks.append(dict(run=r.run_accession,condition=r.condition,stage=r.stage,rep=r.rep,
                     complete_pairs=i<12,source_md5=r.md5,posttrim=proof['posttrim'],
                     hard=proof['hard_high'],full=proof['full_high'],sha=proof['sha']))
    manifest=pd.DataFrame(checks)
    write(manifest,TAB/'mask_subset_sources.tsv')
    meta=samples.iloc[:12].sort_values(['stage','condition','rep']).reset_index(drop=True)
    assert meta.stage.tolist()==['P12']*4+['adult']*8
    assert meta.rep.tolist()==[1,2,1,2]+list(range(1,5))*2
    assert meta.sex.iloc[:4].eq('female').all() and meta.collection.iloc[:4].nunique()==1
    meta['key']=meta.run_accession
    depths=manifest.set_index('run').loc[meta.key].reset_index()
    areas=windows()
    measured,thin=quantify(depths,meta,areas)
    compare(meta,areas,measured,thin)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profiles',type=int,choices=[12,13],required=True)
    main(p.parse_args().profiles)
