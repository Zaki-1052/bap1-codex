# investigations/progression/calibration.py
"""How large a spatial effect is expected if only the measured control error rates change?"""
from data import *
from scipy.stats import spearmanr
from scipy.linalg import solve
import argparse

LABELS={'M_to_M':'dqs_lambda_mc_sensitivity','M_to_H':'dqs_lambda_hmc_specificity',
        'U_to_M':'dqs_puc19_mc_specificity','U_to_H':'dqs_puc19_hmc_specificity',
        'H_to_H':'dqs_ss_sq2hmc_percent_hmc_at_hmc'}
RAW=A/'controls/modc_quantification'
PUC=R/'investigations/assay_qc/puc19_samples.tsv'


def rates():
    files=[]
    for path in [one(E/'upstream/reports','*Definitions.csv'),one(A/'reports','*Definitions.csv'),PUC]:
        files.append(dict(file=str(path),digest=hash_file(path)))
        if path!=PUC:
            s=path.read_text()
            assert all(c in s for c in LABELS.values())
    d=META[['sample_id','stage','condition','batch','sex']].copy()
    for k,v in LABELS.items():d[k]=(1-META[v]) if v.endswith('specificity') else META[v]
    p=read(PUC).query("release=='current' and filter=='exclude_junctions'").set_index('sample_id')
    assert set(p.index)==set(d[d.stage.eq('adult')].sample_id)
    for name,field in [('M','mc_pct'),('H','hmc_pct')]:d[f'Ufiltered_to_{name}']=d.sample_id.map(p[field])*.01
    raw=[]
    for sid in p.index:
        blocks=[]
        for k in ['mc','hmc','modc']:
            path=one(RAW,f'{sid}.*.CG.{k}_bismark.bed.gz')
            files.append(dict(file=str(path),digest=hash_file(path)))
            x=read(path,header=None)
            assert set(x[0])=={'pUC19','Enterobacteriophage_lambda_NCBI_1993-04-28.genome'}
            x=x[x[0]!='pUC19'].copy()
            assert x[1].is_unique and (x[1]+1==x[2]).all()
            x=x.set_index(1)
            den=x[4]+x[5]
            if not blocks:fixed=den
            else:assert den.equals(fixed)
            blocks.append(x[4].rename(k))
        calls=pd.concat(blocks,axis=1)
        assert np.all(calls.modc>=calls.mc+calls.hmc) and np.all(calls.modc<=fixed)
        count=fixed.sum()
        a=calls.sum()/count
        raw.append(dict(sample_id=sid,Mraw_to_M=a.mc,Mraw_to_H=a.hmc,Mraw_to_unknown=a.modc-a.mc-a.hmc,lambda_reads=count))
    d=d.merge(pd.DataFrame(raw),on='sample_id',how='left',validate='one_to_one')
    assert d.sample_id.equals(META.sample_id)
    write(pd.DataFrame(files),TAB/'calibration_inputs.tsv')
    write(d,TAB/'calibration_rates.tsv')
    return d


def matrix(p,variant,h_to_m):
    # A sensitivity model for two typed fractions with implicit remainder.
    # SQ2hmC identifies the true-positive probability but not how misses divide.
    # Assign none, or all, to 5mC. This is deliberately not a fitted test of kinetics.
    q=p.copy()
    adult=q.stage.eq('adult')
    if variant in ['junction','direct']:
        for k in ['M','H']:q.loc[adult,'U_to_'+k]=q.loc[adult,'Ufiltered_to_'+k]
    if variant=='direct':
        for k in ['M','H']:q.loc[adult,'M_to_'+k]=q.loc[adult,'Mraw_to_'+k]
    if variant=='ignore_puc':q[['U_to_M','U_to_H']]=0.
    q['H_to_M']=h_to_m*(1.-q.H_to_H)
    v=q[[a+'_to_'+b for a in ['M','H','U'] for b in ['M','H']]].to_numpy().reshape(len(q),3,2)
    assert np.isfinite(v).all() and (v>=0).all() and (v.sum(axis=-1)<=1.000001).all()
    return v


def assessment(m,p,key):
    observed_m,observed_h=m[:,:,0],m[:,:,1]
    rows=[];uncertainty=[]
    for variant,h_to_m in product(['junction','raw_dqs','direct','ignore_puc'],[0.,1.]):
        coef=matrix(p,variant,h_to_m)
        # Project relative library error on the same age-pooled mixture for both genotypes.
        # Using the observed rather than latent mixture is a first-order calculation.
        # Inversion of the three-state matrix is an algebraic sensitivity, with no clipping.
        corrected=np.zeros_like(m)
        expected=np.zeros_like(m)
        for j in range(16):
            k=coef[j]
            q=np.column_stack([k,1-k.sum(axis=1)])
            z=np.column_stack([m[:,j,:],100-m[:,j,:].sum(axis=1)])
            assert np.linalg.cond(q)<1.2
            v=solve(q.T,z.T).T
            assert np.max(abs(v@q-z))<1.e-6
            corrected[:,j,:]=v[:,:2]
            loc=slice(0,8) if j<8 else slice(8,16)
            pooled=m[:,loc].mean(axis=1)
            expected[:,j,:]=np.column_stack([pooled,100-pooled.sum(axis=1)])@k-pooled
            uncertainty.append(dict(panel=key,variant=variant,h_to_m=h_to_m,sample=p.sample_id.iat[j],
                          n=len(m),outside_simplex=np.any((v<0)|(v>100),axis=1).sum(),
                          mean_M=v[:,0].mean(),mean_H=v[:,1].mean(),
                          actual_M=observed_m[:,j].mean(),actual_H=observed_h[:,j].mean()))
        for name,cols in [('mc',[0]),('hmc',[1]),('total',[0,1])]:
            estimands=[contrast_columns(z[:,:,cols].sum(axis=2)) for z in [m,expected,corrected]]
            for test in ['y','a','interaction','B1','B2','batch']:
                raw,pred,inverse=[s[test].to_numpy() for s in estimands]
                info=dict(panel=key,metric=name,test=test,n=len(m),variant=variant,h_to_m=h_to_m)
                rows.append(dict(**info,raw_mean=raw.mean(),expected_mean=pred.mean(),inverse_mean=inverse.mean(),
                    raw_sd=raw.std(),expected_sd=pred.std(),inverse_sd=inverse.std(),
                    sd_ratio=pred.std()/raw.std(),rho=spearmanr(raw,inverse).statistic,
                    n_positive=(raw>0).sum(),positive_after_inversion=(inverse>0).sum(),
                    prediction_q2=1.-np.mean((raw-pred)**2)/np.mean((raw-raw.mean())**2)))
    return rows,uncertainty


def main():
    p=rates()
    rows=[];checks=[]
    for panel in ['genes','long','grid','atac','ub','ring']:
        t,m=inputs(panel)
        for label,ok in populations(panel,t):
            if label not in ['genes','long','grid','atac_gain','atac_loss','ub_gain','ub_loss','ring_gain','ring_loss']:continue
            a,b=assessment(m[ok],p,label)
            rows.extend(a);checks.extend(b)
            print(label,len(a),len(b),flush=True)
    d=pd.DataFrame(rows)
    write(d,TAB/'calibration.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(checks),TAB/'calibration_sample.tsv.gz',float_format='%.10g')
    show=d.query("panel in ['grid','genes','long'] and test in ['y','a','B1','B2','batch'] and variant=='junction' and h_to_m==0 and metric=='hmc'")
    print(show[['panel','metric','test','raw_mean','expected_mean','inverse_mean','raw_sd','expected_sd','sd_ratio','rho']].round(5).to_string(index=False))
if __name__=='__main__':main()
