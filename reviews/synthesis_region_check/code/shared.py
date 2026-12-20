# reviews/synthesis_region_check/code/shared.py
"""Paths and sample provenance for independent follow-up calculations."""
import os
import sys
import hashlib
from pathlib import Path
from importlib.metadata import version

import numpy as np
import pandas as pd
import pyarrow as pa

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
R=Path(os.environ['RESEARCH'])
W=Path(os.environ['WORK'])
LAB=Path(os.environ.get('LAB_RS','/data2/rs_256'))
REPOS=Path(os.environ['REPOS'])
I=R/'investigations'
D=I/'discordance/results'
C=I/'contacts/results'
N=I/'noncg/results'
U=I/'ub_composition'
OUT=Path(sys.argv[1])
OUT.mkdir(exist_ok=True,parents=True)
PORTABLE=Path(__file__).resolve().parents[1]/'results'
KEY=['chrom','start']
FULL=KEY+['end']
ALL=[f'chr{j}' for j in range(1,20)]
print(sys.version)
print({dep:version(dep) for dep in ['numpy','pandas','scipy','h5py','pyarrow','pyBigWig','scikit-learn','pysam','bioframe']})
print('research',R,'work',W,'output',OUT)
def digest(path):
    with open(path,'rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()

def table(path):
    return pd.read_csv(path,sep='\t')

def emit(x,filename):
    out=OUT/filename
    if out.exists():
        raise FileExistsError(f'Replay in a clean output folder to preserve {out}')
    if filename.endswith('.parquet'):
        x.to_parquet(out,index=False,compression='zstd')
    else:
        x.to_csv(out,index=False,sep='\t',na_rep='NA',float_format='%.13g')
    print(filename,len(x),out.stat().st_size,'bytes',digest(out))

def panel():
    x=pd.read_parquet(D/'regional.parquet',use_threads=False)
    assert len(x)==87797 and x.valid.sum()==86553 and x.chrom.isin(ALL).all()
    assert (x.start%25000==0).all() and (x.end-x.start==25000).all()
    assert not x.duplicated(KEY).any()
    return x.reset_index(drop=True)

def donors():
    meta=table(R/'manifests/evoc_samples.tsv')
    lib=table(I/'acquisition/results/libraries.tsv').set_index('sample_id')
    assert lib.index.is_unique and set(lib.index)==set(meta.sample_id)
    for col in ['stage','sex','batch','condition']:
        assert (lib[col]==meta.set_index('sample_id').loc[lib.index,col]).all()
    link=table(I/'cohorts/results/deep_EM_evoC.tsv')
    assert link.tag.is_unique and len(link)==24
    assert link.groupby('sample').tag.size().eq(3).all()
    lib=lib.loc[lib.stage.eq('adult')].reset_index()
    link=link.merge(lib,left_on='sample',right_on='sample_id',validate='m:1',suffixes=('_donor','_pool'))
    assert len(link)==24
    assert link.sex_pool.str[0].str.upper().equals(link.sex_donor)
    assert link.batch_donor.equals(link.batch_pool)
    assert link.condition_pool.map({'control':'ctrl','mutant':'mut'}).equals(link.condition_donor)
    pilot=link.loc[link.pilot.notna()]
    assert pilot.sex_donor.eq('M').all() and len(pilot)==4
    q=table(N/'sex_and_overlap.tsv')
    q=q.loc[q.cohort=='pilot'].set_index('sample_id')
    assert q.Y_over_X.min()>.5 and set(q.index)==set(pilot.pilot)
    assert pilot.pilot.equals(pilot.condition_donor+'_'+pilot.tag.astype(str))
    assert not set(pilot.tag)&set(link.loc[link.sex_donor.eq('F'),'tag'])
    return lib,link

def calculate(x):
    lib,_=donors()
    for sex in ['female','male','both']:
        for batch in [0,1,2]:
            sub=lib[lib.sex.eq(sex) | (sex=='both')]
            sub=sub[sub.batch.eq(batch) | (batch==0)]
            stem={'female':'F','male':'M','both':'adult'}[sex]+(str(batch) if batch else '')
            raw={}
            for condition,g in sub.groupby('condition'):
                v={f:x[[f+str(i) for i in g.offset]].to_numpy() for f in 'MHT'}
                v['share']=100*v['H']/(v['H']+v['M'])
                raw[condition]={k:u.mean(1) for k,u in v.items()}
            for k in raw['control']:
                reference=raw['control'][k]
                score=raw['mutant'][k]-reference
                for name,values in [(stem+'_'+k,score),(stem+'_'+k+'_ctrl',reference)]:
                    if name in x:
                        np.testing.assert_allclose(values,x[name],atol=1e-10,rtol=0)
                    else:
                        x[name]=values
    return x

def pilot_panel(x):
    # Original pair contrasts derive from four individual males per method.
    # These are alternative pairings of four individuals and are dependent.
    p=pd.read_parquet(PORTABLE/'pilot_omission.parquet',use_threads=False)
    x=x.merge(p,on=KEY,how='left',validate='1:1')
    cols=['emseq_CC','emseq_CAC','wgbs_CC','wgbs_CAC']
    z=x.dropna(subset=cols)
    assert len(z)==85645
    assert not z.filter(like='without3139').isna().any(axis=None)
    return z.reset_index(drop=True)
