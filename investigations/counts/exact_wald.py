# investigations/counts/exact_wald.py
"""Re-estimate the default binary tests on the adult export with each historical covariate set."""
from regional_check import *
from binomial import fit,sample_audit
from scipy.stats import false_discovery_control,norm

def main(what):
    sample=qc_samples().query("stage=='adult'").reset_index(drop=True)
    assert sample.condition.tolist()==['control']*4+['mutant']*4
    write(sample[['sample_id','sex','stage','condition','batch']],OUTDIR/'adult_samples.tsv')
    s=sample.sample_id
    x=np.column_stack([np.ones(8),sample.condition.eq('mutant'),sample.sex.eq('male'),sample.batch.eq(2)])
    tst=[];coef=[];checks=[]
    for unit in what:
        d=read(OUTDIR/f'adult_{unit}_records.tsv.gz')
        assert d.unit.eq(unit).all() and d.source_idx.is_unique
        n=d[s+'_total_c'].to_numpy(float)
        for mark in ['mc','hmc']:
            y=d[s+'_'+mark].to_numpy(float)
            rel=d[mark+'_p'].values
            old=false_discovery_control(rel)
            for design,size in [('sex',3),('sex_batch',4)]:
                rec=dict(unit=unit,mark=mark,design=design)
                g=x[:,:size]
                a=fit(y+1,n+2,g)
                assert a.ok.all()
                # A separate GLM implementation tests the coefficients and uncertainty.
                check=sample_audit(y+1,n+2,g,a,d.source_idx).assign(**rec)
                checks.append(check)
                alt=a.q_fixed.lt(.05)
                near=np.abs(norm.isf(np.maximum(rel,1.e-290)/2)-norm.isf(np.maximum(a.p_fixed,1.e-290)/2))
                beta=a.beta.to_numpy()
                delta=d['new_'+mark+'_delta']
                mismatch=np.sign(beta)!=np.sign(delta)
                test=(old<.05)
                result={**rec,'n':len(d),'called':alt.sum(),'old':test.sum(),'both':(alt&test).sum(),
                        'call_change':(alt!=test).sum(),'max_abs_z_error':near.max(),
                        'median_abs_z_error':np.median(near),'sign_diff':mismatch.sum(),
                        'sign_diff_called':(mismatch&alt).sum(),'median_phi':a.phi.median(),'n_large':d.new_sites.ge(1000).sum(),
                        'median_phi_large':a.phi[d.new_sites.ge(1000)].median(),
                        'q05_scaled':a.q_scaled.lt(.05).sum(),'q05_scaled_t':a.q_scaled_t.lt(.05).sum()}
                print(result,flush=True)
                tst.append(result)
                coef.append(a.assign(**rec,source_idx=d.source_idx,historical_q_auto=old,new_diff=delta,
                                     reported_diff=d[mark+'_delta']))
    write(pd.concat(checks),OUTDIR/'statsmodels_comparison.tsv.gz',float_format='%.11g')
    write(pd.DataFrame(tst),OUTDIR/'wald_comparison.tsv',float_format='%.11g')
    write(pd.concat(coef),OUTDIR/'wald_coefficients.tsv.gz',float_format='%.13g')


if __name__=='__main__':main(['genes','peaks'])
