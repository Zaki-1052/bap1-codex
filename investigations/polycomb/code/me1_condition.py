# investigations/polycomb/code/me1_condition.py
"""Does the H3K36me2-conditioned contrast persist after balancing H3K27me1?"""
from me1_forecast import *
from age_scores import design_for

def covariates(y,label,i):
    vals=np.log2(.25+y).reshape(len(y),2,-1)
    n=vals.shape[2]
    parts=[[0],[1]] if label=='normal' else [[0,1],[2,3]]
    assert len(parts[0])*2==n
    a=vals[:,:,parts[i]].mean(axis=2)
    b=vals[:,:,parts[1-i]].mean(axis=2)
    x=np.column_stack([a[:,0],a[:,0]**2,a[:,1]-a[:,0],(a[:,1]-a[:,0])**2])
    held=np.column_stack([b[:,0],b[:,1],b[:,1]-b[:,0]])
    v=pd.DataFrame(x,columns=['first','first_sq','change','change_sq'])
    return v,held

def solve(x,tag,extras):
    data=assay_panels(x)
    m=data['k36me2'];v=data['k36me3']
    rows=[];mix=[];failed=[]
    for number,(choose,base,verify) in enumerate(pairs('balanced')):
        q=(m[:,1,choose]-m[:,0,choose]).mean(axis=1)
        a,b=np.quantile(q,[.25,.75])
        use=(q<=a)|(q>=b)
        selected=x[use].copy()
        selected['k36_baseline']=m[use,0][:,base].mean(axis=1)
        selected['tri_baseline']=v[use,0][:,base].mean(axis=1)
        cov=design_for(selected,'base')
        if len(extras.columns):
            cov=pd.concat([cov,extras.loc[use].add_prefix('adjust_')],axis=1)
        high=q[use]>=b
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error',PerfectSeparationWarning)
                h,l,bal=weigh(high,cov)
        except (BalanceFailure,PerfectSeparationWarning) as why:
            failed.append(dict(tag=tag,split=number,error=str(why)))
            continue
        z=np.zeros((len(x),2))
        z[use]=np.column_stack([h,l])
        j=z[:,0]-z[:,1]
        mix.append(z)
        rows.append(dict(tag=tag,split=number,ess_high=1/(h@h),ess_low=1/(l@l),
                  upper_n=high.sum(),lower_n=(~high).sum(),max_smd=bal.weighted_smd.abs().max(),
                  selected=j@q,reserved=j@((m[:,1,verify]-m[:,0,verify]).mean(axis=1)),RNA_held=j@x.held_rna))
    if not rows:return None,[],failed
    w=np.mean(mix,axis=0)
    np.testing.assert_allclose(w.sum(axis=0),[1.,1.])
    if tag=='original':
        f=read(TAB/'timing_weights.tsv.gz')
        b=f[f.population.eq('primary')&f.rule.eq('base')].set_index('landmark').loc[x.landmark]
        np.testing.assert_allclose(w,b[['upper','lower']],atol=1e-8)
        print('Verified original 36-way K36 weights for',len(x),'sites')
    return w,rows,failed

def run(label):
    d=load_panel()
    m,n,y=signals(d,label,'map30')
    raw,meta=panels(d,'map30')
    fits=[];signals_out=[];details=[];fail=[];weights=[]
    w0,base_rows,miss=solve(d,'original',pd.DataFrame(index=d.index))
    assert len(base_rows)==36 and not miss
    for split in [0,1]:
        key='A' if split==0 else 'B'
        extras,held=covariates(y,label,split)
        for name in ['original','first','change','both']:
            tag=key+'_'+name
            if name=='original':w=w0;rows=base_rows
            else:
                v=extras if name=='both' else extras.filter(regex='^'+name)
                assert len(v.columns)==(4 if name=='both' else 2)
                w,rows,miss=solve(d,tag,v)
                fail.extend(miss)
            if w is None:continue
            details.extend([{**r,'tag':tag} for r in rows])
            h,l=w.T
            assigned=(h-l)@extras.to_numpy()
            reserved=(h-l)@held
            key0=dict(label=label,selection=key,match=name,n_splits=len(rows),
                 training_first=assigned[0],training_change=assigned[2],
                 held_first=reserved[0],held_second=reserved[1],held_change=reserved[2],
                 k36_held=np.mean([r['reserved'] for r in rows]))
            r,t=evaluate(d,raw,meta,'original',w)
            fits.extend([{**key0,**v} for v in r])
            signals_out.extend([{**key0,**v} for v in t])
            weights.append(pd.DataFrame(dict(landmark=d.landmark,tag=tag,high=h,low=l)))
            print(label,key,name,len(rows),'matched',np.round(assigned,4),'held',np.round(reserved,4),flush=True)
    summary=pd.DataFrame(fits)
    write(summary,TAB/f'conditional_me1_{label}_effects.tsv')
    write(pd.DataFrame(details),TAB/f'conditional_me1_{label}_support.tsv')
    write(pd.DataFrame(fail,columns=['tag','split','error']),TAB/f'conditional_me1_{label}_unsupported.tsv')
    write(pd.DataFrame(signals_out),TAB/f'conditional_me1_{label}_samples.tsv.gz')
    write(pd.concat(weights,ignore_index=True),TAB/f'conditional_me1_{label}_weights.tsv.gz')
    print(summary[summary.statistic.eq('ratio')][['selection','match','held_first','held_change','k36_held',
                  'early','adult','interaction','low','high','RNA_held']].round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=['normal','me1'])
    run(p.parse_args().label)
