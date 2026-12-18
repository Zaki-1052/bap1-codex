# investigations/ring_dna/balance.py
"""Compare H2AK119ub and RING1B groups with overlap weights at held-out control DNA levels."""
from features import *
from scipy.special import expit
from scipy.optimize import minimize
from scipy.stats import t as student
from argparse import ArgumentParser
from itertools import product

COMPARISONS=['activity','inactive','active','all_ring','inactive_loss','ac_loss','absence','activation_only']
REASONS=['unweighted','DNA','ub','initial','initial_DNA','activity','joint']
CHEM=['total','mc','hmc']


def membership(x,panel,which):
    """Overlap populations are defined independently of the DNA outcome."""
    any_ub=x.panel.eq(panel)&x.ub_direction.eq('gain')
    both=any_ub&x.ring_direction.eq('gain')
    tested=any_ub&x.ring_direction.isin(['other','gain'])
    if which=='activity':return both,x.ctrl_ac
    if which=='activation_only':return any_ub&x.ring_direction.eq('other'),x.ctrl_ac
    if which=='inactive':return tested&~x.ctrl_ac,both
    if which=='active':return tested&x.ctrl_ac,both
    if which=='inactive_loss':
        return any_ub&~x.ctrl_ac&x.ring_direction.isin(['other','loss']),x.ring_direction.eq('loss')
    if which=='all_ring':return tested,both
    if which=='ac_loss':return tested&x.ac_direction.eq('loss'),both
    if which=='absence':return tested&x.ac_direction.eq('none'),both
    raise ValueError(which)


def design(df,which,split):
    """The DNA values and the measured outcomes always come from disjoint control pools."""
    data={}
    b='B'+str(split+1)
    for r,age,j in product(['core','flank'],['P12','adult'],['total','hmc']):
        data[f'{r}_{age}_{j}']=df[f'{r}_{age}_{j}_{b}_c'].to_numpy()
    dna=list(data)
    # Broken-stick terms prevent control values at the ends of the interval from dominating.
    for age in ['P12','adult']:
        v=data[f'core_{age}_total']
        for k in [5,20,50,80]:
            name=f'{age}_T_above{k}'
            dna.append(name)
            data[name]=np.maximum(0,v-k)
    simple=['ub_Fold','ub_Conc_ctrl','near_adult_ub_d','near_adult_ub_c']
    tech=['distance','CG','gc','visible_500','cgi','width','q30_near_earlier_batch_c']
    for k,v in zip(['distance','CG','width'],[df.tss_dist,df.cpg,df.ub_width]):data[k]=np.log1p(v.to_numpy())
    initial=[f'near_P12_{k}_c' for k in ['ac','me3','ub']]+['near_adult_me3_c','near_adult_k36me2_c']
    active=[] if which in ('activity','activation_only') else ['near_adult_ac_c','near_adult_atac_c']
    if which=='all_ring':active+=['ctrl_ac']
    response=['near_adult_me3_d','near_adult_k36me2_d','near_adult_ac_d','near_adult_atac_d']
    for k in simple+tech+initial+active+response:
        if k not in data:data[k]=df[k].to_numpy(dtype=float)
    # Hold the magnitude and starting level of H2AK119ub constant in the main comparison.
    basic=simple+tech
    states=basic+initial+active
    for k in ['near_adult_ub_d','ub_Fold','CG','q30_near_earlier_batch_c']:
        data[k+'_sq']=(data[k]-data[k].mean())**2
        basic.append(k+'_sq')
        states.append(k+'_sq')
    fields=dict(unweighted=[],DNA=dna,ub=basic,initial=states,initial_DNA=states+dna,
                activity=states+dna+response[-2:],joint=states+dna+response)
    return pd.DataFrame(data),fields


def overlap(v,y):
    """Logistic overlap weights. Expose poor support and separation as results, without imputation."""
    assert y.dtype==bool and np.isfinite(v).all()
    if not min(y.sum(),(~y).sum()):raise ValueError('no comparison population')
    if not v.shape[1]:
        return y/y.sum(),(~y)/(~y).sum(),dict(status='unweighted',error=np.nan,n_cov=0)
    v=v[:,v.std(0)>1.e-10]
    z=(v-v.mean(0))/v.std(0)
    z=np.column_stack([np.ones(len(y)),z])
    target=y.astype(float)
    # Use exact curvature because hinge terms can be highly collinear near zero.
    # The ridge is identical to the initial limited-memory optimizer's penalty.
    penalty=np.diag(np.r_[0,np.full(z.shape[1]-1,2.e-5)])
    def objective(p):
        q=z@p
        return (np.logaddexp(0,np.where(y,-q,q)).sum()+.5*p@penalty@p,
                z.T@(expit(q)-target)+penalty@p)
    def hessian(p):
        e=expit(z@p)
        return z.T@(z*(e*(1-e))[:,None])+penalty
    score=np.zeros(z.shape[1])
    score[0]=np.log(y.sum()/(~y).sum())
    fit=minimize(objective,score,jac=True,hess=hessian,method='trust-exact',
                 options=dict(gtol=1.e-6,maxiter=500))
    if not fit.success and abs(fit.jac).max()>1.e-5:
        raise ValueError((fit.message,fit.nit,abs(fit.jac).max()))
    e=expit(z@fit.x)
    a=(1-e)*y;b=e*(~y)
    if min(a.sum(),b.sum())<=0:raise ValueError('no support for reweighting')
    mass=min(a.sum()/y.sum(),b.sum()/(~y).sum())
    a/=a.sum();b/=b.sum()
    err=float(abs((a-b)@z).max())
    separated=min(1/(a@a),1/(b@b))<15 or max(a.max(),b.max())>.12
    status='weak' if separated else 'imbalanced' if err>.002 else 'balanced'
    return a,b,dict(status=status,error=err,optimizer_ok=fit.success,gradient=abs(fit.jac).max(),mass=mass,n_cov=z.shape[1]-1)


def features_out(x,hold):
    data={}
    for prefix in ['core','flank','near']:
        for age in ['adult','P12']:
            for form in CHEM:
                label=f'{prefix}_{age}_{form}'
                name=f'{label}_B{hold+1}_'
                for suffix in ['c','d']:
                    data[label+'_'+suffix]=x[name+suffix].to_numpy()
    for form in CHEM:
        data['core_interaction_'+form]=data[f'core_adult_{form}_d']-data[f'core_P12_{form}_d']
        data['ctrl_age_'+form]=data[f'core_adult_{form}_c']-data[f'core_P12_{form}_c']
        data['spatial_'+form]=data[f'core_adult_{form}_d']-data[f'flank_adult_{form}_d']
    for col in ['near_adult_ac_c','near_adult_me3_c','near_adult_ac_d','near_adult_me3_d','near_adult_atac_d',
                'near_adult_k36me2_d','near_adult_ring_d','q30_near_primary_d','q30_near_earlier_batch_d',
                'unique_near_primary_d','unique_near_earlier_batch_d','near_adult_ub_d','ub_Fold','near_adult_gst_d']:
        data[col]=x[col].to_numpy()
    return pd.DataFrame(data)


def analyze(x,panel,which,omit=False,omissions=None):
    take,positive=membership(x,panel,which)
    selected=np.flatnonzero(take)
    high=positive.to_numpy()[selected]
    if min(high.sum(),(~high).sum())<15:raise ValueError((panel,which,'insufficient observed groups'))
    sub=x.iloc[selected].reset_index(drop=True)
    rows=[];status=[];assign=[];check=[]
    for split in [0,1]:
        variables,spec=design(sub,which,split)
        outcomes=features_out(sub,1-split)
        data=outcomes.values
        assert np.isfinite(data).all()
        for model in REASONS:
            base=variables[spec[model]].to_numpy(dtype=float)
            left,right,meta=overlap(base,high)
            hd=dict(panel=panel,comparison=which,select=split+1,evaluate=2-split,model=model)
            status.append(dict(**hd,n1=high.sum(),n0=(~high).sum(),ess1=1/(left@left),ess0=1/(right@right),
                      max1=left.max(),max0=right.max(),**meta))
            if not omit:
                assign.append(pd.DataFrame(dict(**hd,row_index=selected,left=left,right=right)))
                y=variables.values.astype(float)
                avg=left@y;diff=right@y
                for j,key in enumerate(variables):
                    sd=y[:,j].std()
                    check.append(dict(**hd,predictor=key,included=key in spec[model],left=avg[j],right=diff[j],
                                      imbalance=(avg[j]-diff[j])/sd if sd>0 else np.nan))
            vals=[left@data,right@data]
            diff=vals[0]-vals[1]
            if omit and meta['status'] in ['balanced','unweighted']:
                jack=[]
                for c in AUTO:
                    i=sub.chrom.to_numpy()!=c
                    a,b,d=overlap(base[i],high[i])
                    result=(a-b)@data[i]
                    jack.append(result)
                    omissions.append(dict(**hd,omitted=c,min_ess=min(1/(a@a),1/(b@b)),balance=d['status'],
                                              **dict(zip(outcomes.columns,result))))
                j=np.stack(jack)
                h=student.ppf(.975,18)*np.sqrt(18/19*((j-j.mean(0))**2).sum(0))
            else:h=np.full_like(diff,np.nan)
            for j,key in enumerate(outcomes):
                rows.append(dict(**hd,outcome=key,high=vals[0][j],low=vals[1][j],difference=diff[j],
                            chr_lo=diff[j]-h[j],chr_hi=diff[j]+h[j]))
    return rows,status,assign,check


def execute(mode):
    x=properties()
    results=[];support=[];components=[];comparisons=[];omissions=[]
    for panel,which in product(PANELS,COMPARISONS):
        if mode=='omit' and which not in ['activity','inactive','active','all_ring']:continue
        r,s,w,b=analyze(x,panel,which,mode=='omit',omissions)
        results.extend(r);support.extend(s);components.extend(w);comparisons.extend(b)
        print(panel,which,'minimum support',min(min(a['ess1'],a['ess0']) for a in s),flush=True)
    stats=pd.DataFrame(support)
    key=['panel','comparison','model','select','evaluate']
    per=pd.DataFrame(results).merge(stats,on=key,validate='many_to_one')
    if mode=='omit':
        original=read(TAB/'weights_effects.tsv.gz')
        joined=per.merge(original,on=key+['outcome'],validate='1:1')
        assert len(joined)==len(per)
        np.testing.assert_allclose(joined.difference_x,joined.difference_y,atol=1e-6)
        write(pd.DataFrame(omissions),TAB/'refit_chromosomes.tsv.gz',float_format='%.10g')
        write(per,TAB/'weights_omissions.tsv.gz',float_format='%.10g')
    else:
        write(stats,TAB/'weights_support.tsv')
        write(pd.DataFrame(comparisons),TAB/'weights_balance.tsv.gz',float_format='%.10g')
        write(per,TAB/'weights_effects.tsv.gz',float_format='%.10g')
        pd.concat(components,ignore_index=True).to_parquet(TAB/'weights.parquet',compression='zstd',index=False)
    primary=per[per.outcome.isin(['core_adult_total_d','core_adult_total_c','near_adult_ac_d','ctrl_age_total','ub_Fold'])]
    q=primary[primary.panel.eq('ub')].pivot_table(index=['comparison','model'],columns='outcome',values='difference')
    print(q.round(3).to_string())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('mode',choices=['main','omit'])
    execute(p.parse_args().mode)
