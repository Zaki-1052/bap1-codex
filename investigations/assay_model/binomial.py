# investigations/assay_model/binomial.py
"""Check grouped logistic Wald statistics and residual variation among observed libraries."""
import os
os.environ['JOBLIB_MULTIPROCESSING']='0'
from pilot import *
import argparse
from scipy.special import expit
from scipy.stats import false_discovery_control,chi2,norm,f as fisher
import statsmodels.api as sm
import statsmodels, scipy


def grouped(y,n,x):
    """Standard binomial IRLS for a batch of regions. Use only finite interior estimates."""
    assert np.all(n>0) and np.all((y>=0)&(y<=n))
    assert np.linalg.matrix_rank(x)==x.shape[1]
    g=len(n)
    p=x.shape[1]
    v=np.zeros((g,p))
    cov=np.ones_like(v)
    v[:,0]=np.log((y.sum(axis=1)+.5)/((n-y).sum(axis=1)+.5))
    active=(y.sum(axis=1)>0)&((n-y).sum(axis=1)>0)
    # Complete separation can occur at sparsely modified genes. Retain their
    # status explicitly and do not interpret a divergence to infinite log odds.
    ok=np.zeros(g,bool)
    phi=np.full(g,np.nan)
    for turn in range(80):
        rows=np.where(active)[0]
        if not len(rows):break
        b=v[rows]
        eta=b@x.T
        mu=expit(eta)
        w=mu*(1-mu)*n[rows]
        residual=y[rows]-n[rows]*mu
        score=residual@x
        info=x.T@(w[:,:,None]*x[None,:,:])
        dx=np.linalg.solve(info,score[:,:,None])[:,:,0]
        new=b+dx
        finite=(np.abs(new@x.T).max(axis=1)<25)&np.isfinite(new).all(axis=1)
        conv=(np.max(np.abs(dx),axis=1)<1.e-9)&finite
        if conv.any():
            ii=rows[conv]
            cov[ii]=np.diagonal(np.linalg.inv(info[conv]),axis1=1,axis2=2)
            phi[ii]=np.sum(residual[conv]**2/w[conv],axis=1)/(x.shape[0]-p)
            ok[ii]=True
        active[rows[conv|~finite]]=False
        v[rows]=new
    if active.any():raise ValueError(f'{active.sum()} nonconverged interior rows')
    v[~ok]=np.nan
    cov[~ok]=np.nan
    return v,np.sqrt(cov),phi,ok


def designs(m,sim):
    n=len(m)
    real=m.condition.eq('mutant').to_numpy(int)
    sex=m.sex.eq('male').to_numpy(int)
    age=m.stage.unique().item()
    cov=np.column_stack([np.ones(n),real,sex])
    if age=='adult':cov=np.column_stack([cov,m.batch.eq(2)])
    yield 'genotype',cov
    if not sim:return
    # Balanced diagnostic assignments orthogonal to sex, true genotype and
    # (in adults) batch. Hold label of the first observation fixed to avoid
    # including both a contrast and its sign reversal.
    for bit in product([0,1],repeat=n-1):
        z=np.r_[0,bit]
        if not np.allclose((z-.5)@cov,0):continue
        if age=='P12':
            # Every pseudo-group must contain one library from each
            # sex × genotype stratum, unlike the actual genotype contrast.
            if not np.all(z.reshape(4,2).sum(axis=1)==1):continue
        label='pseudo_' + ''.join(map(str,z))
        yield label,np.column_stack([np.ones(n),z,cov[:,1:]])


def fit(y,n,x):
    beta,se,phi,ok=grouped(y,n,x)
    df=len(x)-x.shape[1]
    wald=np.square(beta[:,1]/se[:,1])
    score=wald/np.maximum(1,phi)
    r=dict(ok=ok,beta=beta[:,1],se=se[:,1],phi=phi,wald=wald)
    for name,p in [('fixed',chi2.sf(wald,1)),('scaled',chi2.sf(score,1)),('scaled_t',fisher.sf(score,1,df))]:
        p[~ok]=1
        assert np.all(np.isfinite(p))
        r['p_'+name]=p
        r['q_'+name]=false_discovery_control(p)
    return pd.DataFrame(r)


def sample_audit(y,n,x,data,key):
    rng=np.random.default_rng(431)
    ix=rng.choice(data.index[data.ok],256,replace=False)
    rows=[]
    for j in ix:
        out=sm.GLM(np.column_stack([y[j],n[j]-y[j]]),x,family=sm.families.Binomial()).fit(tol=1.e-10)
        assert out.converged
        b=out.params[1];e=out.bse[1]
        dispersion=out.pearson_chi2/out.df_resid
        z=data.loc[j]
        np.testing.assert_allclose([b,e,dispersion],[z.beta,z.se,z.phi],rtol=5e-5,atol=1.e-7)
        rows.append(dict(source_idx=key[j],beta_diff=z.beta-b,se_diff=z.se-e,disp_diff=z.phi-dispersion))
    return pd.DataFrame(rows)


def summary(values,frame,layer,name,design):
    rows=[]
    good=values.ok
    real=design=='genotype'
    levels={'all':np.ones(len(frame),bool),'both_states_10':frame.interior,
            'lt50':frame.num_contexts.lt(50),'50to199':frame.num_contexts.between(50,199),
            '200to999':frame.num_contexts.between(200,999),'ge1000':frame.num_contexts.ge(1000)}
    if layer=='peaks':levels.update({k:frame.Annotation.eq(k) for k in frame.Annotation.unique()})
    for label,idx in levels.items():
        sub=values.loc[idx]
        if not len(sub):continue
        h=sub[sub.ok]
        r=dict(layer=layer,mark=name,design=design,context=label,n=len(sub),estimable=len(h),
           median_phi=h.phi.median(),phi90=h.phi.quantile(.9),phi95=h.phi.quantile(.95),
           phi_above_2=h.phi.gt(2).sum(),median_depth=frame.loc[idx,'mean_coverage'].median())
        for mode in ['fixed','scaled','scaled_t']:
            q=sub['q_'+mode]
            sig=q.lt(.05)
            r[f'p05_{mode}']=sub['p_'+mode].lt(.05).sum()
            r[f'q05_{mode}']=sig.sum()
            r[f'positive_{mode}']=(sig&sub.beta.gt(0)).sum()
            r[f'negative_{mode}']=(sig&sub.beta.lt(0)).sum()
        if real:
            q=frame.loc[idx,name+'_q']
            delta=frame.loc[idx,name+'_delta']
            r.update(released=q.lt(.05).sum(),mean_delta=delta.mean(),
                     disagree_direction=(np.sign(sub.beta[sub.ok])!=np.sign(delta[sub.ok])).sum(),
                     disagree_direction_called=((np.sign(sub.beta)!=np.sign(delta))&q.lt(.05)&sub.ok).sum())
        rows.append(r)
    return rows


def main(stage,layer,raw_counts):
    print('Versions',np.__version__,pd.__version__,scipy.__version__,statsmodels.__version__,flush=True)
    d=read(TAB/f'{stage}_{layer}_counts.tsv.gz')
    m=read(TAB/f'{stage}_samples.tsv')
    original=read(LEG/f'{stage}_{layer}.tsv.gz')
    assert np.array_equal(d.source_idx,np.where(original.autosome)[0])
    demo=original.autosome.to_numpy()
    print('autosomal population',len(d),flush=True)
    results=[];validation=[];sensitivity=[]
    for mark in ['mc','hmc']:
        y=d[m.sample_id+'_'+mark].to_numpy(float)
        n=d[m.sample_id+'_total_c'].to_numpy(float)
        d['interior']=np.all((y>=10)&(n-y>=10),axis=1)
        # The v1.0.0 Wald routine uses one extra success and one extra
        # failure per pool. Its descriptive means use the original counts.
        if not raw_counts:
            y=y+1
            n=n+2
        raw=d[mark+'_p'].to_numpy(float)
        # Re-derive the FDR on the same autosomal tests before comparing methods.
        released=false_discovery_control(raw)<.05
        for name,x in designs(m,True):
            a=fit(y,n,x)
            print(mark,name,'n valid',a.ok.sum(),'q<.05',a.q_fixed.lt(.05).sum(),'scaled',a.q_scaled.lt(.05).sum(),flush=True)
            if name=='genotype':
                valid=a.ok
                recorded=chi2.isf(raw[valid],1)
                finite=np.isfinite(recorded)&(raw[valid]>1.e-290)
                error=(a.loc[valid,'wald'].to_numpy()[finite]-recorded[finite])
                print('n compare',finite.sum(),'Wald absolute diff',np.quantile(abs(error),[.5,.95,.99,1.]))
                discrepancy=np.abs(norm.isf(np.maximum(raw[valid],1.e-290)/2)-np.minimum(np.sqrt(a.wald[valid]),norm.isf(5.e-291)))
                print('z magnitude differences',np.quantile(discrepancy,[.5,.95,.99,1.]),flush=True)
                print('autosomal BH calls',int(released.sum()),'classification disagreement',int(np.sum(released!=a.q_fixed.lt(.05))))
                audit=sample_audit(y,n,x,a,d.source_idx)
                validation.append(audit.assign(mark=mark))
                results.append(a.assign(mark=mark,source_idx=d.source_idx,released_p=raw,released_q=d[mark+'_q'],
                         auto_q=false_discovery_control(raw),delta=d[mark+'_delta'],ncg=d.num_contexts))
            sensitivity.extend(summary(a,d,layer,mark,name))
    assay=layer if raw_counts else layer+'_published'
    write(pd.concat(validation,ignore_index=True),TAB/f'{stage}_{assay}_statsmodels.tsv')
    write(pd.concat(results,ignore_index=True),TAB/f'{stage}_{assay}_wald.tsv.gz',float_format='%.10g')
    s=pd.DataFrame(sensitivity)
    write(s,TAB/f'{stage}_{assay}_dispersion.tsv')
    print(s[s.design.eq('genotype')][['mark','context','n','estimable','median_phi','phi90','released','q05_fixed',
                      'q05_scaled','q05_scaled_t','disagree_direction_called']].round(3).to_string(index=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['P12','adult'])
    p.add_argument('layer',choices=['genes','peaks'])
    p.add_argument('--raw-counts',action='store_true')
    args=p.parse_args()
    main(args.stage,args.layer,args.raw_counts)
