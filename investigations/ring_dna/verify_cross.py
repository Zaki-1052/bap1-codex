# investigations/ring_dna/verify_cross.py
"""Recalculate the saved genotype differences and intervals via independent statsmodels OLS."""
from common import *
import statsmodels.api as sm
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'


def verify():
    original=read(HERE/'earlier/incorrect_run_lab.tsv.gz')
    full=read(TAB/'cross_lab.tsv.gz')
    freq=read(TAB/'cross_frequency.tsv.gz')
    gu=read(TAB/'cross_gu.tsv.gz')
    for name,f in [('gu',gu),('frequency',freq)]:
        prior=read(HERE/f'earlier/incorrect_run_{name}.tsv.gz')
        assert prior.equals(f)
    samples=read(R/'manifests/evoc_samples.tsv')
    assert full[samples.sample_id].equals(original[samples.sample_id])
    pkeys=['panel','direction','within','stratum','support','region','n']
    check=full.merge(freq[freq.measure.str.startswith('adult_')].assign(mark=lambda x:x.measure.str.slice(6)),
                     on=[*pkeys,'mark'],validate='1:1')
    assert len(check)==len(full)
    np.testing.assert_allclose(check.adult,check['mean'],atol=2e-6)
    # Compare the fitted estimates, uncertainty and interval endpoints to another fitting library.
    out=[]
    stats={}
    for stage,g in samples.groupby('stage'):
        data=g[['condition','sex']+(['batch'] if stage=='adult' else [])].astype(str)
        design=sm.add_constant(pd.get_dummies(data,drop_first=True,dtype=float))
        assert design.columns[1]=='condition_mutant'
        arr=full[g.sample_id].to_numpy()
        model=[sm.OLS(y,design.to_numpy()).fit() for y in arr]
        d=np.array([[z.params[1],z.bse[1],*z.conf_int()[1],z.df_resid] for z in model])
        stats[stage]=d
    d1,d2=stats['P12'],stats['adult']
    se=np.sqrt(d1[:,1]**2+d2[:,1]**2)
    df=se**4/(d1[:,1]**4/d1[:,-1]+d2[:,1]**4/d2[:,-1])
    half=student.ppf(.975,df)*se
    diff=d2[:,0]-d1[:,0]
    stats['age_interaction']=np.column_stack([diff,se,diff-half,diff+half,df])
    for key,z in stats.items():
        for j,s in enumerate(['','_se','_lo','_hi']):
            label=key+s
            a=full[label]
            b=original[label]
            r=z[:,j]
            out.append(dict(column=label,n=len(r),original_max_error=np.max(abs(b-r)),
                            original_errors_over_1e_minus5=np.sum(abs(b-r)>1e-5),max_after=np.max(abs(a-r))))
            np.testing.assert_allclose(a,r,atol=2e-5)
    q=pd.DataFrame(out)
    write(q,TAB/'verified_ols.tsv')
    print(q.to_string(index=False))
    # Reconstruct a full 2x feature comparison from original peak rows.
    b=read(TAB/'peak_estimates.tsv.gz')
    m=read(OUT/'ub.tsv.gz')
    ring=read(OUT/'ring.tsv.gz')
    x=b[b.panel.eq('ub') & b.direction.eq('gain')].copy()
    assert (m.iloc[x.row].direction=='gain').all() and len(x)==15567
    for label in ('gain','loss','other'):
        ref=ring[ring.clean&ring.direction.eq(label)]
        t=overlap_mask(x.assign(start=x.center,end=x.center+1),ref)
        np.testing.assert_array_equal(t,x.ring_direction.eq(label))
    x['switch']=(x.total_b1< -5)&(x.total_b2< -5)
    print(x.groupby(['ring_direction','ac_direction']).agg(n=('row','size'),mean=('total_adult','mean'),below_both=('switch','sum')))
    print('checked arithmetic',len(full),'rows',len(gu),'external',len(freq),'frequency',flush=True)


if __name__=='__main__':verify()
