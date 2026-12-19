# reviews/mixture_critique/verify.py
"""Independently join coordinates and recheck the primary P7/P21 mixture means."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

ROOT=Path(os.environ['RESEARCH'])
RAW=Path(os.environ['WORK'])/'retained'
OLD=ROOT/'investigations/direction/results'
OUT=Path(__file__).resolve().parent/'results'
REF=['Granule','Purkinje','Golgi','MLI','MLI_Cdh22','Bergmann','Oligo']


def main():
    prior=pd.read_csv(OUT/'laas_levels.tsv',sep='\t')
    primary=prior[(prior.coverage=='five')&(prior.mature==7)&(prior.additional==False)]
    subset=pd.read_csv(OUT/'ranks.tsv.gz',sep='\t')
    cohort=pd.read_csv(ROOT/'investigations/acquisition/results/libraries.tsv',sep='\t')
    files=pd.read_csv(OLD/'atlas_classes.tsv',sep='\t')
    refs={}
    for cell in REF:
        parts=[]
        for row in files[files.category==cell].itertuples():
            with np.load(RAW/f'direction/atlas/{cell}_{row.half}.npz') as h:
                parts.append(h['counts'].sum(axis=1,dtype='i8'))
        assert len(parts)==2
        m,n=np.sum(parts,axis=0).T
        refs[cell]=np.divide(m*100.,n,out=np.full(len(n),np.nan),where=n>0)
    blocks=[]
    for i in range(1,20):
        with np.load(RAW/f'direction/selected/chr{i}.npz') as lab, np.load(
                  RAW/f'mixture_critique/mapped/chr{i}.npz') as ref:
            loc=np.searchsorted(ref['pos10'],lab['pos'])
            np.testing.assert_array_equal(loc,lab['grid'])
            np.testing.assert_array_equal(ref['pos10'][loc],lab['pos'])
            a=ref['counts'][loc]
            keep=(a[:,:,1]>=5).all(1)
            assert np.all(ref['strand'][loc[keep]]!=0)
            frame=pd.DataFrame(lab['lab'][:,:,0].astype(float),columns=cohort.sample_id)
            frame['chrom']=i
            frame['start']=lab['pos']//500*500
            for j,name in enumerate(['P7','P21']):
                frame[name]=np.divide(100.*a[:,j,0],a[:,j,1],out=np.full(len(loc),np.nan),where=keep)
            blocks.append(frame)
    obs=pd.concat(blocks,ignore_index=True)
    for name,values in refs.items():obs[name]=values
    valid=obs.dropna()
    groups=valid.groupby(['chrom','start'])
    means=groups.mean()
    means['n']=groups.size()
    ledger=[]
    for row in primary.itertuples():
        a=subset[(subset.screen==row.screen)&(subset.arm==row.arm)]
        selected=a[a['rank']<=np.ceil(row.pct*a.total/100.)]
        joint=selected.set_index(['chrom','start']).join(means,how='inner')
        assert len(joint)==row.windows and joint.n.sum()==row.dyads
        check=joint[['P7','P21',*REF]].mean().to_dict()
        for stage in ['P12','adult']:
            s=3-int(str(row.screen)[1 if stage=='adult' else 0])
            samples=cohort[cohort.stage==stage]
            take=samples[samples.batch==s] if stage=='adult' else samples[samples.sample_id.str.endswith(str(s))]
            for t in take.itertuples():
                label=stage+('_C_' if t.condition=='control' else '_M_')+t.sex[0].upper()
                check[label]=joint[t.sample_id].mean()
        error=max(abs(getattr(row,key)-value) for key,value in check.items())
        assert error<1.e-5
        ledger.append(dict(screen=row.screen,arm=row.arm,pct=row.pct,windows=len(joint),
                           dyads=joint.n.sum(),profiles=len(check),worst_error=error))
    assert len(ledger)==16
    report=pd.DataFrame(ledger)
    print(report.to_string(index=False))
    report.to_csv(OUT/'verified.tsv',sep='\t',index=False)


if __name__=='__main__':main()
