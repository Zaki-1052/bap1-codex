# investigations/sequence/moment_summary.py
"""Compare sequence effects before and after adjustment by crossed control moments."""
from cross_moments import *
from summarize import ORDER

TARGETS=[COVS.index(name) for name in Y]
EXAMPLES=[('loss_ac_loss','gain_ac_loss'),('gain_both','gain_neither'),
          ('loss_ac_loss','loss_ac'),('gain_ac_loss','gain_ac'),('ub_gain','ub_other'),
          ('atac_loss','atac_gain'),('loss','gain'),('P20_high','P20_low')]


def jack(x):
    total=x.sum(1,keepdims=True)
    return np.concatenate([total,total-x],axis=1)


def fit_cross(m,ctl,include):
    fields=(SEQ if include else [])+ctl
    if not fields:
        return np.zeros((*m.shape[:-2],0,len(Y))),dict(min_eigen=1.,condition=1.,error='')
    idx=[COVS.index(t) for t in fields]
    xx=m[...,idx,:][...,idx]
    d=np.diagonal(xx,axis1=-2,axis2=-1)
    if d.min()<=0:return None,dict(min_eigen=np.nan,condition=np.nan,error='nonpositive variance')
    s=np.sqrt(d)
    corr=xx/(s[...,None,:]*s[...,:,None])
    eig=np.linalg.eigvalsh(corr)
    low=eig[...,0].min()
    cond=(eig[...,-1]/eig[...,0]).max() if low>0 else np.inf
    error='indefinite' if low<=0 else ('weak' if cond>10000 else '')
    info=dict(min_eigen=low,condition=cond,error=error)
    if error:return None,info
    xy=m[...,idx,:][...,TARGETS]
    beta=np.linalg.solve(xx,xy)
    np.testing.assert_allclose(xx@beta,xy,atol=1.e-6,rtol=1.e-8)
    return beta,info


def losses(m,ctl,include):
    # Leave out groups of entire chromosomes. Empirical risk is the cross-product
    # of the prediction errors in different sex pools at the same locations.
    idx=[COVS.index(t) for t in ((SEQ if include else [])+ctl)]
    y=m[...,TARGETS,:][...,TARGETS]
    observed=np.diagonal(y,axis1=-2,axis2=-1).sum(1)
    if not idx:return observed,''
    risk=np.zeros_like(observed)
    for k in range(5):
        test=np.arange(19)%5==k
        coef,report=fit_cross(m[:,~test].sum(1),ctl,include)
        if coef is None:return None,report['error']
        kg=m[:,test].sum(1)
        xx=kg[:,idx,:][:,:,idx]
        xy=kg[:,idx,:][:,:,TARGETS]
        risk+=np.diagonal(y[:,test].sum(1),axis1=-2,axis2=-1)
        risk+=(coef*((xx@coef)-2*xy)).sum(1)
    return risk,''


def get(depth):
    index=read(TAB/f'moments_{depth}_support.tsv',dtype={'split':str})
    with np.load(TAB/f'moments_{depth}.npz') as saved:
        assert list(saved['fields'])==COVS
        vals=saved['values']
        assert len(index)==len(vals) and np.all(np.isfinite(vals))
    for group,d in index.groupby('group'):
        hs=pd.MultiIndex.from_product([ORDER,AUTO],names=['split','chrom'])
        t=d.assign(row=d.index).set_index(['split','chrom']).reindex(hs,fill_value=-1)
        use=t.row.to_numpy()
        matrices=np.where((use>=0)[:,None,None],vals[use],0).reshape(4,19,len(COVS),len(COVS))
        sz=np.maximum(t[['n_tiles','n_dyads']].to_numpy(),0).reshape(4,19,2)
        yield group,matrices,sz


def save_est(key,v,variables,store):
    # split x full/omission x predictors x outcomes
    values=ranges(v)
    assert all(t.shape==(len(variables),len(Y)) for t in values.values())
    for j,l in enumerate(variables):
        for k,t in enumerate(Y):
            store.append(dict(**key,feature=l,outcome=t,**{n:q[j,k] for n,q in values.items()}))


def main(depth):
    results=[];diagnostics=[];comparisons=[];test=[]
    estimates={}
    for group,g,sz in get(depth):
        n=sz.sum(1)
        base=dict(depth=depth,group=group,tiles_min=n[:,0].min(),tiles_max=n[:,0].max(),
                  dyads_min=n[:,1].min(),dyads_max=n[:,1].max())
        raw=jack(g)
        weight=jack(sz)[:,:,[0]]
        assert weight.min()>0
        cov=raw/weight[...,None]
        observed=np.diagonal(cov[...,TARGETS,:][...,TARGETS],axis1=-2,axis2=-1)
        save_est({**base,'adjustment':'unfitted'},observed[:,:,None,:],['cross_covariance'],results)
        for label,ct in CONTROL.items():
            common=dict(**base,adjustment=label)
            coef,diag=fit_cross(cov,ct,True)
            diagnostics.append(dict(**common,**diag))
            if coef is None:continue
            estimates[group,label]=coef[:,:,:len(SEQ)]
            save_est(common,coef,SEQ+ct,results)
            before,err1=losses(g,ct,False)
            after,err2=losses(g,ct,True)
            if err1 or err2:
                diagnostics.append(dict(**common,condition=np.nan,min_eigen=np.nan,error='prediction '+(err1 or err2)))
                continue
            q=observed[:,0].mean(0)
            residual=(before/n[:,[0]]).mean(0)
            incremental=((before-after)/n[:,[0]]).mean(0)
            for name,v,u,w in zip(Y,q,residual,incremental):
                test.append(dict(**common,outcome=name,baseline=v,residual=u,sequence_improvement=w,
                     fraction_of_observed=w/v if v>0 else np.nan,
                     fraction_after_adjustment=w/u if u>0 and v>0 else np.nan))
    for u,v in EXAMPLES:
        for label in CONTROL:
            if (u,label) in estimates and (v,label) in estimates:
                save_est(dict(depth=depth,group=u,reference=v,adjustment=label),
                         estimates[u,label]-estimates[v,label],SEQ,comparisons)
    out=pd.DataFrame(results)
    write(out,TAB/f'cross_effects_{depth}.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(diagnostics),TAB/f'cross_fit_{depth}.tsv')
    write(pd.DataFrame(test),TAB/f'cross_prediction_{depth}.tsv',float_format='%.10g')
    write(pd.DataFrame(comparisons),TAB/f'cross_differences_{depth}.tsv.gz',float_format='%.10g')
    print('condition failures',pd.DataFrame(diagnostics).error.value_counts().to_dict())
    sel=out.query("outcome=='total_adult' and feature in ['A','TM']")
    print(sel.pivot(index=['group','feature'],columns='adjustment',values='value').round(3).to_string())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('depth',choices=[3,8],type=int)
    main(p.parse_args().depth)
