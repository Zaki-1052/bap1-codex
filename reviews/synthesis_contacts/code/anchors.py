# reviews/synthesis_contacts/code/anchors.py
"""Choose chromatin-defined contacts independent of Hi-C genotype effects or loop discovery."""
from pathlib import Path
from functools import partial
import hashlib
import os

import h5py
import numpy as np
import pandas as pd
import scipy
import pyBigWig as bw

OUT=Path(__file__).resolve().parents[1]
R=OUT.parents[1]
W=Path(os.environ['WORK'])
M=Path(os.environ['REPOS'])/'mariner_hi-c'
REF=W/'reference_data/mm10.fa.fai'
MAP=W/'retained/nuclear/lab25'
AUTO=[f'chr{i}' for i in range(1,20)]
STEP=25000
FIELDS=['chrom','start','end']
BANDS={'short':(4,40),'middle':(40,120),'long':(120,None)}
PANELS=['hub','ordinary','top01','next05_2','next2_10','top10',
        'hub_ring','hub_local','hub_joint','hub_nohox','ac_top','ac_ordinary','early_hub']
SAMPLE=[f'{age}_{genotype}_M{i}' for age in ('adult','P13') for genotype in ('ctrl','mut') for i in (1,2,3)]


def hash_file(path):
    with open(path,'rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()


def grid(file):
    assert file.attrs['bin-size']==STEP and file.attrs['storage-mode']=='symmetric-upper'
    names=file['chroms/name'].asstr()[:]
    assert all(c in names for c in AUTO)
    return pd.DataFrame({'chrom':names[file['bins/chrom'][:]],'start':file['bins/start'][:],
                         'end':file['bins/end'][:]})


def weights(open_map,d):
    ice=open_map['bins/GW_ICE']
    assert ice.attrs['converged'] and not ice.attrs['divisive_weights']
    v=ice[:]
    v[~np.isfinite(v)|(v<=0)]=np.nan
    return v/np.nanmedian(v[d.chrom.isin(AUTO)])


def hit(d,bed):
    """Mask a window on any overlap with a blacklisted half-open interval."""
    keep=np.zeros(len(d),bool)
    for c,idx in d.groupby('chrom').indices.items():
        xx=d.iloc[idx]
        region=bed[bed.chrom==c]
        keep[idx]=(np.searchsorted(np.sort(region.start),xx.end,side='left')>
                   np.searchsorted(np.sort(region.end),xx.start,side='right'))
    return keep


def windows():
    """Take the intersection mask before ranking, without looking at contact differences."""
    refs={}; masks=[]
    for p in [REF,R/'results/core/genes.tsv.gz',M/'tads/cre_artifact_blacklist.bed',
              M/'abc/reference/mm10_merged_blacklist.bed',R/'results/core/individual_tracks.tsv',
              R/'investigations/nuclear/results/lab25.tsv']:
        refs[str(p)]=hash_file(p)
    sizes=pd.read_table(REF,header=None,index_col=0)[1].to_dict()
    source=pd.read_table(R/'investigations/nuclear/results/lab25.tsv')
    for i,name in enumerate(SAMPLE):
        age,sample=name.split('_',1)
        path=MAP/(name+'.cool')
        rec=source.loc[source.age.eq(age)&source['sample'].eq(sample)].iloc[0]
        digest=hash_file(path)
        assert digest==rec.sha256
        refs[str(path)]=digest
        with h5py.File(path,'r') as f:
            d=grid(f)
            assert f.attrs['sum']==rec.total
            if i==0:
                base=d.copy()
                for c in AUTO:
                    x=d.loc[d.chrom==c]
                    np.testing.assert_array_equal(x.start,np.arange(0,sizes[c],STEP))
                    np.testing.assert_array_equal(x.end,np.minimum(x.start+STEP,sizes[c]))
            else:
                assert d.equals(base)
            w=weights(f,d)
        masks.append((w>=.2)&(w<=5))
    full=d.end-d.start==STEP
    ok=np.all(masks,axis=0)&d.chrom.isin(AUTO).to_numpy()&full.to_numpy()
    for p in [M/'tads/cre_artifact_blacklist.bed',M/'abc/reference/mm10_merged_blacklist.bed']:
        bed=pd.read_table(p,names=FIELDS,header=None,usecols=[0,1,2])
        ok&=~hit(d,bed)
    assert ok.sum()==87196
    print('Phase 1 common mask',int(ok.sum()))
    cre=pd.DataFrame([['chr6',64725000,64735000],['chr8',30000000,72000000]],columns=FIELDS)
    ok&=~hit(d,cre)
    print('Phase 2 expanded exclusion',int(ok.sum()))
    d['valid']=ok
    genes=pd.read_table(R/'results/core/genes.tsv.gz')
    hox=genes.loc[genes.name.str.fullmatch('Hox[abcd][0-9]+')].groupby('chrom',as_index=False).agg(
        start=('start','min'),end=('end','max'))
    assert len(hox)==4
    hox.start-=1000000; hox.end+=1000000
    hox.to_csv(OUT/'checks/hox.tsv',sep='\t',index=False)
    d['hox']=hit(d,hox)
    return refs,d


def add_chromatin(refs,d):
    meta=pd.read_table(R/'results/core/individual_tracks.tsv')
    labels={('adult','me3'):4,('P12','me3'):4,('adult','ac'):5,('adult','ring'):3}
    checks=[]
    for (age,mark),n in labels.items():
        t=meta.query('stage==@age and mark==@mark and condition=="ctrl" and role=="primary"')
        assert len(t)==n
        if mark=='ring':
            assert sorted(int(y.split('260810_index_')[1].split('_')[0]) for y in t.path)==[1,3,5]
        signals=np.zeros((len(d),n))
        for j,row in enumerate(t.itertuples()):
            path=W/'retained/signal'/(row.track+'.h5')
            refs[str(path)]=hash_file(path)
            with h5py.File(path,'r') as h:
                assert h.attrs['track']==row.track and h.attrs['sha256']==row.sha256
                for c in AUTO:
                    k=np.flatnonzero(d.chrom.eq(c)&(d.end-d.start==STEP))
                    signals[k,j]=h[c][:len(k)*500].reshape(-1,500).mean(axis=1,dtype='float64')
            # Validate exact means using the original stored BigWig for each track.
            rng=np.random.default_rng(45532)
            choices=rng.choice(np.flatnonzero(d.valid),size=10,replace=False)
            assert Path(row.path).is_file(),row.path
            with bw.open(row.path) as f:
                actual=[f.stats(d.at[k,'chrom'],int(d.at[k,'start']),int(d.at[k,'end']),type='mean',exact=True)[0] for k in choices]
            np.testing.assert_allclose(signals[choices,j],actual,atol=1.e-6,rtol=3.e-6)
            checks.append(dict(track=row.track,source=row.path,source_sha256=row.sha256,n_windows=len(actual),
                               max_error=max(abs(actual-signals[choices,j]))))
        z=pd.DataFrame(signals[d.valid,:],index=d.index[d.valid])
        assert np.isfinite(z.to_numpy()).all()
        # Mean rank across individual libraries resists an outlier in one. Use fixed genome order for ties.
        d[age+'_'+mark]=z.rank(axis=0,pct=True,ascending=False).mean(axis=1)
        d[age+'_'+mark+'_percent']=d[age+'_'+mark].rank(pct=True,method='first')*100
        assert d[age+'_'+mark+'_percent'].notna().equals(d.valid)
    pd.DataFrame(checks).to_csv(OUT/'checks/chromatin.tsv',sep='\t',index=False)
    return d


def classify(d):
    r=d.adult_me3_percent
    d['hub']=r<=.5
    d['ordinary']=(r>2.5)&(r<=12)
    d['top01']=r<=.1
    d['next05_2']=(r>.5)&(r<=2)
    d['next2_10']=(r>2)&(r<=10)
    d['top10']=r<=10
    d['hub_ring']=d.hub&(d.adult_ring_percent<=2)
    d['hub_nohox']=d.hub&~d.hox
    d['ac_top']=d.adult_ac_percent<=.5
    d['ac_ordinary']=(d.adult_ac_percent>2.5)&(d.adult_ac_percent<=12)
    d['early_hub']=d.P12_me3_percent<=.5
    # hub_local retains every hub in a short pair. hub_joint also requires a long cis partner.
    d['hub_local']=False
    d['hub_joint']=False
    for c in AUTO:
        idx=d.index[d.chrom.eq(c)&d.hub].to_numpy(); a=d.loc[idx,'start'].to_numpy()
        diff=np.abs(a[:,None]-a[None,:])
        ok=((diff>=100000)&(diff<1000000)).any(axis=1)
        d.loc[idx[ok],'hub_local']=True
        while ok.any():
            joint=ok & (((diff>=100000)&(diff<1000000))[:,ok].any(axis=1)) & ((diff>=3000000)[:,ok].any(axis=1))
            if np.array_equal(joint,ok):
                break
            ok=joint
        d.loc[idx[ok],'hub_joint']=True
    assert not d.loc[~d.valid,PANELS].to_numpy().any()
    return d


def pairs(d):
    rows=[]
    for field in PANELS:
        inc=d[field].to_numpy()
        rows0={name:{'pairs':0,'arms':0,'chromosomes':0} for name in BANDS}
        for c in AUTO:
            k=d.index[d.chrom.eq(c)&inc].to_numpy()
            diff=np.abs(k[:,None]-k[None,:])
            for name,(lo,hi) in BANDS.items():
                opp=diff>=lo
                if hi is not None: opp &= diff<hi
                rows0[name]['pairs']+=opp.sum()//2
                rows0[name]['arms']+=opp.any(axis=1).sum()
                rows0[name]['chromosomes']+=int(opp.any())
        n=d.loc[inc].groupby('chrom').size().to_numpy()
        rows0['trans']=dict(pairs=(n.sum()**2-(n*n).sum())//2,arms=n.sum(),chromosomes=len(n))
        for name,row in rows0.items():
            rows.append(dict(panel=field,band=name,all_bins=int(n.sum()),**row))
    z=pd.DataFrame(rows)
    print(z.to_string(index=False))
    z.to_csv(OUT/'results/support.tsv',sep='\t',index=False)


if __name__=='__main__':
    print('Versions',pd.__version__,np.__version__,h5py.__version__,scipy.__version__,bw.__version__)
    refs,d=windows()
    d=classify(add_chromatin(refs,d))
    pairs(d)
    d.to_csv(OUT/'data/grid.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(refs.items(),columns=['path','sha256']).to_csv(OUT/'checks/map_sources.tsv',sep='\t',index=False)
