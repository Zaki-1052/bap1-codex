# reviews/audit_primary/balance.py
"""Check held-out weighted distributions and assignment signs beyond matched means."""
from inputs import ROOT, WORK, record, save, screens, tsv
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import wasserstein_distance


def comparison(y,weight,case):
    # Exact weighted empirical CDF distance. Integrate through the last
    # point at each distinct level, including ties only once.
    levels,idx=np.unique(y,return_inverse=True)
    cdf=np.cumsum(np.bincount(idx,weights=np.where(case,weight,-weight)))
    assert abs(cdf[-1])<1.e-9
    distance=wasserstein_distance(y[case],y[~case],weight[case],weight[~case])
    np.testing.assert_allclose(distance,abs(cdf[:-1])@np.diff(levels),atol=1.e-9)
    row={'max_cdf_distance':float(abs(cdf).max()),'wasserstein':distance}
    for arm,sel in [('KR',case),('Ac',~case)]:
        w=weight[sel]
        z=y[sel]
        mu=z@w
        row[arm+'_n']=len(z)
        row[arm+'_mean']=mu
        row[arm+'_sd']=np.sqrt(w@((z-mu)**2))
        for q,level in zip([10,50,90],np.quantile(z,[.1,.5,.9],weights=w,method='inverted_cdf')):
            row[arm+'_p'+str(q)]=level
    return row


def check():
    cols=['chrom','start','flag_both','flag_ac_loss']+[f'{v}{i}' for v in ('total','hmc','mc') for i in range(16)]
    path=WORK/'retained/acquisition/full_panel.parquet'
    with path.open('rb') as f:
        print(path,hashlib.file_digest(f,'sha256').hexdigest())
    z=pd.read_parquet(path,columns=cols,use_threads=False)
    assert z.index.equals(pd.RangeIndex(len(z)))
    lib=tsv('acquisition/results/libraries.tsv').set_index('sample_id')
    weights=pd.read_parquet(record(ROOT/'regulatory_dna/results/gain_quadratic_main_weights.parquet'),use_threads=False)
    archived=tsv('regulatory_dna/results/gain_quadratic_main_assignments.tsv.gz')
    fit=tsv('regulatory_dna/results/calibration_gain_quadratic.tsv').set_index('name')
    comparison_rows=[]
    tests=[]
    for s,sex,(ctrl,mut) in screens(lib):
        e,a=map(int,s)
        name=f'gain_quadratic_{s}_{sex}'
        hold=lib[(lib.stage=='P12')&lib.index.str.endswith(sex+'-'+str(3-e))]
        ind=[int(hold.offset[hold.condition==t].item()) for t in ['control','mutant']]
        ind.extend([lib.at[k,'offset'] for k in (ctrl,mut)])
        log=fit.loc[name]
        selected=[int(j) for j in log.selection.split(',')]
        roles=[*ind,*selected,log.calibration_early,log.calibration_adult]
        assert len(set(roles))==len(roles)==10
        assert [log.held_early,log.held_adult]==ind[::2]
        f=WORK/'retained/regulatory_dna'/(name+'.parquet')
        assert hashlib.sha256(record(f).read_bytes()).hexdigest()==log.sha256
        predictions=pd.read_parquet(f,use_threads=False)
        for mode,model in [('core','calibrated'),('common','full')]:
            tag=dict(mode=mode,model=model,early=e,adult=a,test_sex=sex)
            def select(d):
                return d[np.logical_and.reduce([(d[k]==v).values for k,v in tag.items()])]
            w=select(weights)
            reported=select(archived).set_index('arm')
            assert w.site.is_unique and set(reported.index)=={'case','other','difference'}
            win=z.loc[w.site]
            pred=predictions.loc[w.site]
            assert pred[['chrom','start']].equals(win[['chrom','start']])
            assert np.all(win.flag_both^win.flag_ac_loss)
            case=w.case.values
            weight=w.weight.values
            assert weight.min()>0
            np.testing.assert_array_equal(win.flag_both,case)
            np.testing.assert_allclose([weight[case].sum(),weight[~case].sum()],1)
            _,idx=np.unique(np.floor(pred[['pred_p12','pred_adult','pred_p12h','pred_adulth']].to_numpy()/[10,10,5,5]),axis=0,return_inverse=True)
            assert len(set(zip(idx,w.cell)))==len(np.unique(idx))==w.cell.nunique()
            mismatch=abs(np.bincount(idx,np.where(case,weight,-weight))).sum()
            assert mismatch<1e-5
            values={}
            for channel in ['total','mc','hmc']:
                young,early,adult,late=win[[f'{channel}{j}' for j in ind]].to_numpy(float).T
                for k,x in [('P12_ctrl',young),('P12_mut',early),('adult_ctrl',adult),('adult_mut',late),
                            ('P12',early-young),('adult',late-adult),('normal',adult-young),
                            ('mut_age',late-early),('interaction',late-adult-early+young)]:
                    item=channel+'_'+k
                    values[item]=x
                    if k in ['P12_ctrl','adult_ctrl','normal']:
                        comparison_rows.append(dict(**tag,endpoint=item,**comparison(x,weight,case)))
            y=np.column_stack(list(values.values()))
            one,two=weight[case]@y[case],weight[~case]@y[~case]
            discrepancy=np.abs(reported.loc[['case','other','difference'],list(values)].to_numpy(float)-np.stack([one,two,one-two]))
            assert discrepancy.max()<1.e-7
            j=list(values).index('total_adult')
            tests.append(dict(**tag,prediction_bins=1+idx.max(),sum_abs_weight_imbalance=mismatch,
                max_discrepancy=discrepancy.max(),adult_KR=one[j],adult_Ac=two[j],difference=one[j]-two[j]))
    out=pd.DataFrame(comparison_rows)
    t=pd.DataFrame(tests)
    print(t.to_string(index=False))
    print(out.groupby(['mode','endpoint'])[['max_cdf_distance','wasserstein','KR_mean','Ac_mean','KR_sd','Ac_sd']].mean().round(4).to_string())
    save(out,'balance.tsv')
    save(t,'recount.tsv')


if __name__=='__main__':
    check()
