# investigations/gene_contacts/code/mutant.py
"""Answer the reviewer's question about control versus mutant partner direction on identical support."""
from inputs import (COOL,MAPS,ROOT,CONT,TARGET,AUTOS,AGES,SAMPLES,TRACK,read,note,save)
from pixels import scores,direct
from strength import load,contrast,COLUMNS,weights
import numpy as np
import pandas as pd
import h5py
import sys

ALL=SAMPLES+[s.replace('ctrl','mut') for s in SAMPLES]
PAIR=['center','same','other']


def load_weights(samples):
    # The previous grid eligibility already includes all reference masks, even in neighboring bins.
    ref=read(CONT/'results/map_files.tsv')
    rows=[]
    for s in samples:
        age,key=s.split('_',1)
        path=COOL/('adult_reps/'+key+'.5000.raw.cool' if age=='adult' else 'P13/reps/'+key+'_merged.5000.cool')
        note(path)
        dig=ref.loc[ref.path.str.endswith('/'+path.name),'sha256']
        assert dig.tolist()==[TRACK[-1][-1]]
        z=read(MAPS/f'{s}_coverage.parquet')
        w=np.load(note(MAPS/f'{s}_ice.npy'))
        with h5py.File(path,'r') as h:
            assert h.attrs['bin-size']==5000 and h.attrs['storage-mode']=='symmetric-upper'
            chrnames=h['chroms/name'].asstr()[:]
            chrom=chrnames[h['bins/chrom'][:]]
            auto=np.isin(chrom,AUTOS)
            assert np.array_equal(chrom[auto],z.chrom)
            assert np.array_equal(h['bins/start'][:][auto],z.start)
        d=z.mid+z.far
        rate=d/d.groupby(z.chrom).transform('median')
        w=w[auto]
        keep=(w>0)&np.isfinite(w)&rate.between(.2,4.).to_numpy()
        q=z[['chrom','start']].set_index(['chrom','start'])
        q[s]=np.divide(1.,w,out=np.zeros(len(q)),where=keep)
        assert rate[keep].corr(pd.Series(w)[keep],method='spearman')>.8
        rows.append(q)
    return pd.concat(rows,axis=1)


def extract():
    c=load_weights(ALL)
    t=read(TARGET/'triples.parquet')
    records=[]; rawchecks=[]; compare=[]
    for chrom in AUTOS:
        # "valid" is the six-control mask calculated by inputs.py before any direction screen.
        old=pd.read_parquet(PathScratch/(chrom+'_weights.parquet'))
        x=c.loc[chrom].sort_index().copy()
        assert np.array_equal(x.index,old.index*5000)
        x=x.reset_index(drop=True)
        for name in SAMPLES:
            np.testing.assert_allclose(x[name],old[name],atol=1.e-12)
        x['valid']=old.valid&x[ALL].gt(0).all(axis=1)
        ok=x.valid&x.valid.shift(1,fill_value=False)&x.valid.shift(-1,fill_value=False)
        sub=t[t.chrom.eq(chrom)]
        pick=ok.to_numpy()[sub[PAIR].to_numpy()].all(axis=1)
        sub=sub[pick].copy()
        ind=sub[PAIR].to_numpy()
        dat=sub[PAIR+['chrom','focal','partner']].copy()
        ids=sub.index.to_numpy()
        for s in ALL:
            raw=np.load(note(MAPS/f'{s}_{chrom}.npy'),mmap_mode='r')
            info=scores(x,raw,ind,chrom,s)
            # The primary grid already had direct control spot checks. Add mutant pixels.
            if '_mut_' in s:
                rawchecks.extend(direct(s,chrom,ind,info,raw,x))
            for arm in ['same','other']:
                col=f'{s}_ice_area_{arm}'
                dat[col]=info[0][col].to_numpy(dtype='f4')
                if s in SAMPLES:
                    prior=sub[col].to_numpy()
                    now=dat[col].to_numpy()
                    r=np.corrcoef(prior,now)[0,1]
                    assert r>.99
                    compare.append([chrom,s,arm,len(sub),r])
        dat['id']=ids
        records.append(dat)
        print(chrom,len(sub),flush=True)
    out=pd.concat(records).sort_values('id')
    assert out.id.is_unique
    save(out,'shared_grid.parquet')
    save(pd.DataFrame(rawchecks,columns=['chrom','sample','center','bin','arm','ice','raw']),'direct_mutant.tsv')
    save(pd.DataFrame(compare,columns=['chrom','sample','arm','n','r']),'control_restriction.tsv')
    save(pd.DataFrame(TRACK,columns=['root','file','bytes','sha256']),'sources_mutant.tsv')


def measure():
    d=read(TARGET/'shared_grid.parquet')
    t,v=load('grid')
    ids=d.id.to_numpy()
    cols=['chrom','focal','partner',*PAIR]
    assert t.iloc[ids][cols].reset_index(drop=True).equals(d[cols])
    t=t.iloc[ids].reset_index(drop=True)
    y={k:x[ids] for k,x in v.items()}
    keys=[(gt,age) for gt in ['ctrl','mut'] for age in AGES]
    values={}
    for gt,age in keys:
        fields=[f'{age}_{gt}_M{j}_ice_area_{arm}' for j in [1,2,3] for arm in ['same','other']]
        values[gt+'_'+age]=d[fields].to_numpy('f8').reshape(-1,3,2).mean(axis=1)
    supports=[]; estimates=[]
    for cutoff in [1.,1.5]:
        same,other={},{}
        for key,ab in values.items():
            same[key]=ab[:,0]>cutoff*ab[:,1]
            other[key]=ab[:,1]>cutoff*ab[:,0]
        for arm,by in [('other',other),('same',same)]:
            conditions={**by,'ctrl_both':by['ctrl_P13']&by['ctrl_adult'],
                             'mut_both':by['mut_P13']&by['mut_adult'],
                             'all_four':np.logical_and.reduce(list(by.values()))}
            for name,ok in conditions.items():
                tag=arm+'_'+str(cutoff)
                for target,ab in values.items():
                    direction=1 if arm=='other' else 0
                    subset=ab[ok]
                    g=d.focal.to_numpy()[ok]
                    w=weights(g)
                    raw=subset[:,direction]>subset[:,1-direction]
                    supports.append([name,tag,target,len(g),len(np.unique(g)),int(raw.sum()),
                                     np.average(raw,weights=w),np.average(by[target][ok],weights=w)])
                contrast(t,y,ok,[tag,name],estimates)
    stats=pd.DataFrame(estimates,columns=COLUMNS).rename(columns={'population':'condition'})
    cols=['assignment','condition','measured','triples','genes','same_direction_rows','direction','threshold_agree']
    tab=pd.DataFrame(supports,columns=cols)
    save(stats,'mutant_response.tsv')
    save(tab,'mutant_directions.tsv')
    print('common',len(t),t.focal.nunique())
    print(stats[stats.stat.eq('rho_gap')&stats.target.isin(['T','F','F-T'])].pivot(index=['condition','group','rows','genes'],
       columns='target',values='value').round(4).to_string())
    print(tab[tab.assignment.str.startswith('ctrl')&tab.condition.str.startswith('other')].pivot(
       index=['condition','assignment'],columns='measured',values='direction').round(4))


if __name__=='__main__':
    if len(sys.argv)==1:
        from inputs import TEMP as PathScratch
        extract()
    measure()
