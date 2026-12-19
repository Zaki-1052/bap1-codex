# investigations/polycomb/code/zic_sites.py
"""Contrast selected H2AK119ub gains in the same locus, maintaining the original summit positions."""
from anchors import *
from zic_locus import effects, LO, HI, REG
from zic_sides import difference

SITE1='ub_295'
SITE2='ub_223'
CHOSEN=[SITE1,SITE2,'ub_1912','ub_2858']
def site_table():
    sites=read(TAB/'joint_sites_all.tsv.gz')
    d=sites[sites.chrom.eq(REG)&sites.center.between(LO,HI)].sort_values('center').reset_index(drop=True)
    assert len(d)==16
    ids=d.landmark.str.replace('ub_','',regex=False).astype('int64')
    x=fetch('ub','local').set_index('row').loc[ids].reset_index()
    assert np.array_equal(x.start,d.center-2000)
    assert np.array_equal(x.end,d.center+2001)
    a=read(TAB/'ring_site_support.tsv.gz').set_index('landmark').loc[d.landmark]
    assert np.array_equal(a.center,d.center)
    z=summarize(x)
    for k in ['ub_d','ac_d','me3_d','k36me2_d','e_me3_d']:
        np.testing.assert_allclose(z[k],d[k],atol=1e-6)
    ledger=pd.concat([d,z[[k for k in z if k not in d]],cgsummary(x),a[['all_name','nearest_name','nearest_type',
                      'ring_gain','ring_touched','map30_both_strict','unique_both_strict','map30_LFC']].reset_index(drop=True)],axis=1)
    peaks=read(TAB/'zic_riegman.tsv')
    overlap=[]
    for v in ledger.itertuples(index=False):
        ref=peaks[(peaks.pif_start<=v.center)&(peaks.pif_end>v.center)]
        overlap.append([len(ref),ref.active.sum(),','.join(sorted(set(ref.PIF_position)))])
    ledger[['n_contacts','n_marked_contacts','PIFs']]=pd.DataFrame(overlap)
    write(ledger,TAB/'zic_summits.tsv')
    raw=x.assign(region=d.landmark)
    write(raw,TAB/'zic_summit_libraries.tsv.gz')
    tab=effects(raw)
    write(tab,TAB/'zic_summit_effects.tsv')
    print(ledger[['landmark','center','Fold','ub_d','ac_d','me3_d','ref_ctrl','ref_mut','ring_d','ring_gain','relative_new','sum_d','n_contacts']].round(3).to_string(index=False))
    return raw.set_index('region')

def site_diffs(raw):
    samples=LIB[LIB.role.eq('primary')]
    rows=[]
    cols=['n','ctrl','mut','effect','low','high','se','df']
    for left,right in [(SITE1,SITE2),('ub_1912',SITE2),('ub_2858',SITE2),('ub_1912',SITE1)]:
        for (mark,age),d in samples.groupby(['mark','stage']):
            a=raw.loc[left,d.track].to_numpy(float)
            b=raw.loc[right,d.track].to_numpy(float)
            scores=[('log1p',np.log2(1+a)-np.log2(1+b)),('native',a-b)]
            if min(a.min(),b.min())>0:scores.append(('ratio',np.log2(a/b)))
            for label,v in scores:rows.append([left,right,age,mark,label,*difference(v,d.condition,d.batch)])
        x=cgrates(raw.loc[[left,right]])
        z=x[0]-x[1]
        assert np.isfinite(z).all()
        qc=qc_samples()
        for age,d in qc.groupby('stage'):
            batch=d.sex+'_'+d.sample_id.str.endswith('-B2').astype(str)
            gt=d.condition.replace({'control':'ctrl','mutant':'mut'})
            for mark,v in [('mc',z[:,0]),('hmc',z[:,1]),('sum',z.sum(axis=1))]:
                rows.append([left,right,age,mark,'fraction',*difference(v[d.index],gt,batch)])
    result=pd.DataFrame(rows,columns=['left','right','stage','mark','scale',*cols])
    write(result,TAB/'zic_summit_comparison.tsv')
    print(result[(result.left==SITE1)&result['scale'].isin(['log1p','percentage','fraction'])].round(3).to_string(index=False))
def hi_c():
    d=read(TAB/'zic_contact_libraries.tsv.gz')
    a=d[(d.anchor=='Zic_TSS')&d.scheme.eq('ice')&d.flank.eq(1)].pivot(index=['age','sample'],columns='partner',values='oe')
    assert len(a)==12
    e=read(TAB/'zic_contact_sides.tsv')
    check=e[(e.a=='P7_90698')&(e.b=='P7_91957')&e.view.eq('both')&e.flank.eq(1)&e.scheme.eq('ice')&e.measure.eq('log_oe')].iloc[0]
    scores=np.log2(a.P7_90698/a.P7_91957)
    z=scores.reset_index(name='preference')
    z['condition']=z['sample'].str.split('_').str[0]
    mu=z.groupby(['age','condition']).preference.mean().unstack()
    ds=mu.mut-mu.ctrl
    np.testing.assert_allclose(ds.loc[['P13','adult']],check[['early_effect','adult_effect']].to_numpy(float))
    np.testing.assert_allclose(np.diff(ds.loc[['P13','adult']]),check.difference)
    write(a.join(scores.rename('preference')).reset_index(),TAB/'zic_contact_choices.tsv')
if __name__=='__main__':
    data=site_table()
    site_diffs(data)
    hi_c()
