# investigations/granule_dna/overlap_age.py
"""Are the chemical contributions comparable at the SAME positions in the two studies?

The control labels are the original disjoint P12/adult windows. External
BS and OxBS measure separate fragments. Do not combine absolute ages into
a common time course. This is a post hoc comparability audit.
"""
from common import *
import sys
from collections import defaultdict
from scipy.stats import t

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
sys.path.insert(0,str(HERE.parent/'evoc_strands'))
import verify as lab
import primary as em
REG=R/'investigations/direction/results'
EFFECTS=['Laas_P7','Laas_P21','evoC_P12','evoC_adult','Laas_age','evoC_age',
         'age_difference','adult_mutant','adult_effect']
FIELDS=['T','M','H','untyped','M_minus_H']
SCREENS=['11','12','21','22']


def source():
    d,meta,counts=lab.extract()
    assert len(d)==211420 and meta.offset.tolist()==list(range(16))
    y,depth=lab.percentages(counts)
    cohort=np.zeros((len(d),4,2,2),dtype=int)
    qa=read(TAB/'counts_all.tsv').set_index('chrom')
    valid=d[['gain'+s for s in SCREENS]+['loss'+s for s in SCREENS]].any(axis=1).values
    for chrom in AUTO:
        path=W/f'retained/granule_dna/panels/all/{chrom}.npz'
        assert hash_file(path)==qa.at[chrom,'sha256']
        ids=np.flatnonzero(valid&d.chrom.eq(chrom).to_numpy())
        q=d.iloc[ids]
        with np.load(path) as f:
            assert list(f['rules'])[0]=='main'
            assert f['levels'].tolist()==[['P7','BS'],['P7','OxBS'],['P21','BS'],['P21','OxBS']]
            idx=f['site'].searchsorted(q.pos0.to_numpy())
            np.testing.assert_array_equal(f['site'][idx],q.pos0)
            cohort[ids]=f['counts'][0,idx]
        direct=W/f'retained/direction/selected/{chrom}.npz'
        assert hash_file(direct)==read(REG/'common.tsv').set_index('chrom').at[chrom,'sha256']
        with np.load(direct) as f:
            np.testing.assert_array_equal(f['pos'][idx],q.pos0)
            for col in ['code','shift']:np.testing.assert_array_equal(f[col][idx],q[col])
            for side in ['gain','loss']:
                for s in SCREENS:
                    np.testing.assert_array_equal(f['masks'][idx,list(f['labels']).index(side+'_'+s)],q[side+s])
    n=cohort.sum(3)
    ext=np.divide(100*cohort[...,1],n,where=n>0,out=np.full(n.shape,np.nan))
    T=ext[:,[0,2]]
    M=ext[:,[1,3]]
    z=np.stack([T,M,T-M,np.zeros_like(T)],axis=-1)
    return d,meta,y,z,np.minimum(n.min((1,2)),depth.min((1,2)))


def fit(x,y,ch,rule):
    # One response for each stage and chemistry. A separate calculation
    # for the unadjusted oriented average uses only its sign as a predictor.
    z=[]
    for omitted in range(20):
        keep=ch!=omitted
        if rule=='slope':
            b,_,rank,sv=np.linalg.lstsq(x[keep],y[keep],rcond=None)
            assert rank==7 and sv.max()/sv.min()<100
            result=b[1]
        elif rule in ['strong','aligned']:
            result=np.mean(np.sign(x[keep,1])[:,None]*y[keep],axis=0)
        else:raise KeyError(rule)
        z.append(result)
    return np.stack(z)


def observations(s,md,external,local,site):
    e,a=map(int,s)
    early=(md.stage.eq('P12')&md.sample_id.str.endswith('-'+str(3-e))).to_numpy()
    adult=(md.stage.eq('adult')&md.batch.eq(3-a)).to_numpy()
    ctrl=md.condition.eq('control').to_numpy()
    ans=[external[site,j] for j in [0,1]]
    for selection in [early&ctrl,adult&ctrl,adult&~ctrl]:
        idx=np.where(selection)[0]
        assert len(idx)==2 and md.iloc[idx].sex.nunique()==2
        ans.append(local[site][:,idx].mean(1))
    c,d,p,q,m=ans
    series=np.stack([c,d,p,q,d-c,q-p,d-c-q+p,m,m-q],axis=1)
    assert series.shape==(len(site),9,2,4) and np.isfinite(series).all()
    gaps=series[:,:,0]-series[:,:,1]
    np.testing.assert_allclose(gaps[:,:,0],gaps[:,:,1:].sum(-1),atol=1e-10)
    return np.concatenate([gaps,(gaps[:,:,1]-gaps[:,:,2])[...,None]],axis=2)


def main():
    print('Inputs',hash_file(TAB/'counts_all.tsv'),hash_file(REG/'em_panel.parquet'),hash_file(lab.PANEL))
    frame,libs,local,external,depth=source()
    X=em.matrix(frame)
    alleles=frame.chrom.str[3:].astype(int).to_numpy()
    tests={'slope':np.ones(len(X),bool),'strong':abs(X[:,1])>=2,
           'aligned':(abs(X[:,1])>=1)&(np.sign(X[:,1])*X[:,3]>=.5)}
    results=defaultdict(dict)
    coverage=[];values=[]
    for s in SCREENS:
        for group in ['gain','loss']:
            for count in [1,2,3]:
                for rule,flag in tests.items():
                    loc=np.flatnonzero((depth>=count)&frame[group+s].to_numpy()&flag)
                    key=(group,count,rule)
                    minimum=200 if rule=='slope' else 100
                    ok=len(loc)-np.bincount(alleles[loc],minlength=20).max()>=minimum
                    coverage.append(dict(screen=s,group=group,minimum=count,rule=rule,n=len(loc),eligible=ok))
                    if not ok:continue
                    obs=observations(s,libs,external,local,loc)
                    a=fit(X[loc],obs.reshape(len(loc),-1),alleles[loc],rule).reshape(20,9,5)
                    np.testing.assert_allclose(a[:,4]-a[:,5],a[:,6],atol=1e-8)
                    np.testing.assert_allclose(a[:,:,0],a[:,:,1:4].sum(2),atol=1e-8)
                    results[key][s]=a
        print(s,len(results),flush=True)
    q=pd.DataFrame(coverage)
    write(q,TAB/'shared_ages_coverage.tsv')
    for (group,count,rule),part in results.items():
        if set(part)!=set(SCREENS):continue
        p=q[(q.group==group)&(q.minimum==count)&(q.rule==rule)]
        avg=np.mean(np.stack([part[s] for s in SCREENS]),axis=0)
        margin=t.ppf(.975,18)*np.sqrt(18)*avg[1:].std(0)
        for i,effect in enumerate(EFFECTS):
            for j,field in enumerate(FIELDS):
                v=avg[0,i,j];width=margin[i,j]
                values.append(dict(group=group,minimum=count,rule=rule,effect=effect,field=field,
                    n_min=p.n.min(),n_max=p.n.max(),estimate=v,lo=v-width,hi=v+width,
                    **{'s'+s:part[s][0,i,j] for s in SCREENS}))
    summary=pd.DataFrame(values)
    write(summary,TAB/'shared_ages.tsv',float_format='%.12g')
    print(summary.query("group=='gain' and minimum==1 and rule=='slope'").pivot(
          index='effect',columns='field',values='estimate').round(4).to_string())
    print(summary.query("group=='gain' and effect=='age_difference' and field=='M_minus_H'").round(4).to_string(index=False))


if __name__=='__main__':main()
