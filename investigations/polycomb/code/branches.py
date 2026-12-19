# investigations/polycomb/code/branches.py
"""Compare high vs low local H3K27me3 response at similar H2AK119ub and H3K27ac levels."""
from models import *
from scipy.special import expit
from scipy.linalg import qr
import statsmodels.api as sm
import warnings
from statsmodels.tools.sm_exceptions import PerfectSeparationWarning
from scipy.stats import t

U=['Fold','Conc_ctrl','lnwidth','ub_c','ub_d','n_ub_d','n_ub_c']
AC=['ac_c','ac_d','n_ac_c','n_ac_d']
LOC=['gc','lnref','depth','lntss','protein_body','cgi','e_me3_c','atac_c']
ADULT=['atac_d','pc_c','pc_d','rna_cov_mean','rna_cov_change','f_ub_c','f_ub_d','f_ac_c','f_ac_d']
FAR=['f_me3_c','f_me3_d','e_me3_d','e_ac_c','e_ub_c','e_ub_d','e_ac_d']
MODES={'raw':[],'ub':U,'ac':U+AC,'loc':U+AC+LOC,'state':U+AC+LOC+ADULT,'context':U+AC+LOC+ADULT+FAR}
FEATURES=[
    'Fold','Conc_ctrl','ub_c','ub_d','ac_c','ac_d','atac_c','atac_d','pc_c','pc_d','rna_cov_change','rna_near_100_change',
    'e_me3_d','e_me3_c','e_ac_d','e_ub_d','f_me3_c','f_me3_d','focal_d','me3_c','me3_m','me3_d','me3_ld',
    'me3_a_d','me3_b_d','me3_gain','me3_loss','epi_me3','epi_me3_mut','historic_Fold','historic_gain',
    'ring_c','ring_m','ring_d','ring_ld','n_ring_d','f_ring_d','ring_gain','ring_loss','ring_touched',
    'k36me2_c','k36me2_d','k36me3_c','k36me3_d','f_k36me2_d','f_k36me3_d','k27me1_c','k27me1_d','k27me1_m',
    'z_c','z_d','zac_c','zac_d','zub_c','zub_d','e_z_c','e_zac_c','z_minus_ac','z_minus_zac',
    'sum_c','sum_d','mc_d','hmc_d','share_d','n_sum_d','n_hmc_d','f_sum_d','f_hmc_d','f_share_d','gst_d']

class BalanceFailure(RuntimeError):
    """The requested observed-moment match could not be obtained."""

def weigh(target,design):
    """Overlap weights from an unpenalized main-effects logit, with numerical balance checks."""
    y=np.asarray(target,dtype=bool)
    if design.shape[1]==0:
        return y.astype(float)/y.sum(), (~y).astype(float)/(~y).sum(), pd.DataFrame()
    x=design.to_numpy(dtype=float)
    assert np.isfinite(x).all()
    scaled=StandardScaler().fit_transform(x)
    _,r,piv=qr(scaled,pivoting=True,mode="economic")
    use=piv[:np.sum(abs(np.diag(r))>1e-8)]
    fit=sm.GLM(y.astype(float),sm.add_constant(scaled[:,use]),family=sm.families.Binomial()).fit(maxiter=120,tol=1e-10)
    if not fit.converged:raise BalanceFailure('logistic fit did not converge')
    p=expit(fit.model.exog@fit.params)
    w=np.where(y,1-p,p)
    hi=w*y;lo=w*(~y)
    if min(hi.sum(),lo.sum())<1e-7:raise BalanceFailure('near-zero common support')
    hi/=hi.sum();lo/=lo.sum()
    bal=pd.DataFrame(dict(feature=design.columns,unweighted_smd=scaled[y].mean(axis=0)-scaled[~y].mean(axis=0),
                             weighted_smd=(hi-lo)@scaled))
    err=bal.weighted_smd.abs().max()
    if not np.isfinite(err) or err>=1.e-5:raise BalanceFailure(f'weighted standardized difference {err}')
    return hi,lo,bal

def design(d,mode,assignment):
    features=MODES[mode].copy()
    if not features:return pd.DataFrame(index=d.index)
    if assignment in ('me3_a_d','me3_b_d') and mode in ('loc','state'):
        # Use the selection half only for baseline balance. The other half estimates the extent of acquisition.
        features=features+[assignment.replace('_d','_c')]
    xx=d[features].astype(float)
    for var in ['Fold','ub_c','ub_d','ac_c','ac_d','atac_c','e_me3_c','gc','lnref','lntss','pc_c','pc_d','f_me3_d']:
        if var in xx:xx[var+'_sq']=xx[var]**2
    for k,v in [('ub_c','ub_d'),('ac_c','ac_d'),('ub_d','ac_d')]:
        if k in xx and v in xx:xx[k+'_by_'+v]=xx[k]*xx[v]
    x=pd.concat([xx,pd.get_dummies(d.chrom,dtype=float,drop_first=True)],axis=1)
    return x

def augment(q):
    a=read(OUT/'ring.tsv.gz')
    a=a[a.clean].copy()
    x=point(q)
    return q.assign(ring_gain=overlap_mask(x,a[a.direction.eq('gain')]),ring_loss=overlap_mask(x,a[a.direction.eq('loss')]),
                    ring_touched=overlap_mask(x,a),historic_gain=(q.historic_Fold.gt(0)&q.historic_FDR.lt(.05)).where(q.historic_Fold.notna()))

def test_frame(use,assay='ub',subset='main',window='local'):
    # Compare exactly the same population across balance models. Protect adequate common-CG support.
    x=inputs(use=use,assay=assay,subset='active',window=window)
    y=x.loc[~x.epi_me3 & (x.ncg>0)].dropna(subset=MODES['context']).reset_index(drop=True)
    if subset=='distal':y=y[(y.tss_dist>2000)&~y.cgi]
    elif subset=='promoter':y=y[y.tss_dist<=2000]
    elif subset=='aclost':y=y[y.ac_loss]
    elif subset=='external':y=y[y.ext_ac_P60==2]
    elif subset!='main':raise ValueError(subset)
    return augment(y.reset_index(drop=True))

def estimates(d,hi,lo,b=2000):
    feats=d[FEATURES].to_numpy(dtype=float)
    present=np.isfinite(feats)
    vals=np.nan_to_num(feats)
    chrnames,ix=np.unique(d.chrom,return_inverse=True)
    K=len(chrnames)
    # Column-specific denominators handle available-case supplementary outcomes only.
    rng=np.random.default_rng(52013)
    boot=rng.multinomial(K,np.ones(K)/K,size=b)
    outs=[]
    for w in [hi,lo]:
        ys=np.zeros((K,vals.shape[1]));n=np.zeros_like(ys)
        np.add.at(ys,ix,vals*w[:,None]);np.add.at(n,ix,present*w[:,None])
        val=np.divide(ys.sum(axis=0),n.sum(axis=0),out=np.full(vals.shape[1],np.nan),where=n.sum(axis=0)>0)
        den=boot@n
        res=np.divide(boot@ys,den,out=np.full_like(den,np.nan),where=den>0)
        outs.append((val,res))
    a,m=outs[0];z,v=outs[1]
    low,high=np.nanquantile(m-v,[.025,.975],axis=0)
    return pd.DataFrame(dict(feature=FEATURES,high=a,low=z,difference=a-z,chr_lower=low,chr_upper=high,
                  n_high=((hi>0)[:,None]&present).sum(axis=0),n_low=((lo>0)[:,None]&present).sum(axis=0)))

def contrasts(q,which,save_all=True):
    rows=[]; balances=[]; weights=[]; supp=[]
    for assignment,modes in which:
        floor,ceil=np.quantile(q[assignment],[.25,.75])
        upper=q[assignment]>=ceil;lower=q[assignment]<=floor
        assert not np.any(upper&lower)
        d=q[upper|lower].reset_index(drop=True)
        sel=d[assignment].to_numpy()>=ceil
        for mode in modes:
            meta=dict(grouping=assignment,mode=mode)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error",PerfectSeparationWarning)
                    w1,w0,bal=weigh(sel,design(d,mode,assignment))
            except (BalanceFailure,PerfectSeparationWarning) as exc:
                print("support absent",meta,exc,flush=True)
                supp.append({**meta,"n":len(q),"n_high":sel.sum(),"n_low":sum(~sel),"reason":str(exc)})
                continue
            s=dict(n=len(q),n_high=sel.sum(),n_low=(~sel).sum(),high_cut=ceil,low_cut=floor,
                   ess_high=1/(w1@w1),ess_low=1/(w0@w0),max_high=w1.max(),max_low=w0.max())
            supp.append({**meta,**s})
            if len(bal):balances.append(bal.assign(**meta))
            weights.append(pd.DataFrame(dict(landmark=d.landmark,source=d[assignment],is_high=sel,w_high=w1,w_low=w0)).assign(**meta))
            rows.append(estimates(d,w1,w0).assign(**meta))
    return [pd.concat(sub,ignore_index=True) for sub in (rows,balances,weights)]+[pd.DataFrame(supp)]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('use',choices=['training','holdout','all'])
    args=ap.parse_args()
    q=test_frame(args.use)
    which=[('me3_d',list(MODES)),('me3_a_d',['raw','loc','state']),('me3_b_d',['raw','loc','state']),
           ('focal_d',['raw','loc','state'])]
    t,b,w,s=contrasts(q,which)
    key='branch_'+args.use
    for suf,x in [('effects',t),('balance',b),('weights',w),('support',s)]:
        write(x,TAB/(key+'_'+suf+('.tsv.gz' if suf=='weights' else '.tsv')))
    print(s.round(3).to_string(index=False))
    print(t[(t.grouping=='me3_d')&(t['mode']=='loc')].round(4).to_string(index=False))
    print(t[t.feature.isin(['ring_d','k36me2_d','me3_d','mc_d','hmc_d','sum_d','k27me1_d','pc_d'])].pivot(
        index=['grouping','mode'],columns='feature',values='difference').round(4).to_string())
if __name__=='__main__':
    main()
