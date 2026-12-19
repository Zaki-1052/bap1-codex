# investigations/polycomb/code/k36_six.py
"""Use all six H3K36 pairs, accounting for shared mice between assays and balanced sexes."""
from k36split import *
from joint import calibrated,classify
from events import compare
from itertools import permutations,product
from measure import cgrates,ecolumns

def assay_panels(d):
    m=read(TAB/'k36_metadata.tsv')
    assert len(m)==24 and m.tag.nunique()==12
    x=m.sort_values(['mark','condition','rep'])
    for _,y in x.groupby('mark'):
        assert y.sex.to_list()==['M','M','M','F','F','F']*2
        assert y.rep.to_list()==list(range(1,7))*2
    vals={mark:k36matrix(d,mark,add4=(mark=='k36me2')) for mark in SPLIT_MARKS}
    return vals

def contrasts(use,d,vals):
    # Leave the original frozen training thresholds untouched.
    cut=read(TAB/'joint_thresholds.tsv')
    k36=vals['k36me2'][:,1]-vals['k36me2'][:,0]
    e=np.searchsorted(cut.e_me3_d,d.e_me3_d)+1
    assert (e==d.early).all()
    rows=[];freq=[]
    for label,a in [('all6',k36),('males',k36[:,:3]),('females',k36[:,3:])]:
        score=a.mean(axis=1)
        limits=np.quantile(score[~d.held],[1/3,2/3])
        for mode,bounds in [('initial',cut.k36me2_d.to_numpy()),('reestimated',limits)]:
            marks=np.searchsorted(bounds,score)+1
            upper=(e==3)&(marks==1)
            lower=(e==1)&(marks==3)
            select=upper|lower
            q=d[select].reset_index(drop=True)
            if use=='holdout':
                raise ValueError('Thresholds must come from the nonheld chromosomes')
            for scope,keep in [('training',~d.held),('holdout',d.held),('all',np.ones(len(d),bool))]:
                record=dict(selection=label,rule=mode,left=bounds[0],right=bounds[1])
                for k in ['relative_new','cross','cross_both','GT1','ring_gain']:
                    freq.append({**record,**compare(d[keep],upper[keep],d.loc[keep,k],k,scope)})
                if scope!='all':continue
                for i in range(len(d)):
                    rows.append([label,mode,d.landmark.iat[i],e[i],marks[i],score[i],upper[i],lower[i]])
    tab=pd.DataFrame(freq)
    write(tab,TAB/'six_joint_rates.tsv')
    print(tab[tab.endpoint.eq('relative_new')][['selection','rule','subset','events_case','n_case','events_other','n_other','rr']].round(3).to_string(index=False))
    data=pd.DataFrame(rows,columns=['selection','rule','landmark','early','k36','difference','upper','lower'])
    write(data,TAB/'six_joint_members.tsv.gz')
    return data

def pairs(selection):
    if selection=='balanced':
        # One male and one female pair at each stage, assigned without overlap.
        for a,b in product(permutations(range(3)),permutations(range(3,6))):
            yield tuple(np.array(q) for q in zip(a,b))
    elif selection in ['males','females']:
        ids=range(3) if selection=='males' else range(3,6)
        # For sex-specific checks use all three pairs for selection. No claim of
        # independent baseline balance or within-sex H3K36 confirmation here.
        other=np.setdiff1d(range(6),list(ids))
        yield np.array(list(ids)),np.array([],dtype=int),other
    else:raise ValueError(selection)

def mkweights(d,mark,source,selection,rna):
    x=d.copy()
    x['rna_start']=rna[:,0,[0,1,3]].mean(axis=1)
    a=source[mark]
    b=source['k36me3' if mark=='k36me2' else 'k36me2']
    rows=[];weights=[];failed=[]
    for step,(s,t,v) in enumerate(pairs(selection)):
        assert len(set(s.tolist()+t.tolist()+v.tolist()))==6
        x['score']=(a[:,1,s]-a[:,0,s]).mean(axis=1)
        if len(t):
            x['baseline']=a[:,0,t].mean(axis=1)
            x['other_baseline']=b[:,0,t].mean(axis=1)
        p,q=x.score.quantile([.25,.75])
        keep=(x.score>=q)|(x.score<=p)
        sub=x[keep].reset_index(drop=True)
        target=sub.score.ge(q)
        design=specs(sub,'expression') if len(t) else design_forecast(sub,'loc',mark+'_d')
        label=dict(selection=selection,mark=mark,step=step)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error',PerfectSeparationWarning)
                h,l,bal=weigh(target,design)
        except (BalanceFailure,PerfectSeparationWarning) as exc:
            failed.append({**label,'reason':str(exc)})
            continue
        mat=np.zeros((len(x),2))
        mat[keep]=np.c_[h,l]
        weights.append(mat)
        j=mat[:,0]-mat[:,1]
        rows.append(dict(**label,pick=','.join(map(str,s+1)),balance=','.join(map(str,t+1)),validation=','.join(map(str,v+1)),
            n_upper=target.sum(),n_lower=(~target).sum(),ess_upper=1/(h@h),ess_lower=1/(l@l),
            max_smd=bal.weighted_smd.abs().max(),chosen=j@x.score,held=j@((a[:,1,v]-a[:,0,v]).mean(axis=1)),
            other_held=j@((b[:,1,v]-b[:,0,v]).mean(axis=1)),me3=j@x.me3_d,ac=j@x.ac_d,ub=j@x.ub_d,
            held_RNA=j@((rna[:,1,[2,4,5,6]]-rna[:,0,[2,4,5,6]]).mean(axis=1))))
    if not rows:raise ValueError(('no usable splits',mark,selection,len(d),failed))
    w=np.mean(weights,axis=0)
    np.testing.assert_allclose(w.sum(axis=0),np.ones(2))
    return w,pd.DataFrame(rows),failed

def cpg(d,h,l):
    raw=fetch('ub','local',columns=['row',*ecolumns()]).set_index('row').loc[d.row]
    values=cgrates(raw)
    qc=qc_samples()
    assert np.isfinite(values).all()
    alpha=np.tensordot(h,values,axes=(0,0))
    beta=np.tensordot(l,values,axes=(0,0))
    records=[]
    for i,r in qc.iterrows():
        batch=(2 if r.sample_id.endswith('B2') else 1) if r.stage=='adult' else 0
        for measure,method in [('mc',lambda x:x[0]),('hmc',lambda x:x[1]),('sum',np.sum)]:
            records.append(dict(stage=r.stage,library=r.sample_id,batch=batch,sex=r.sex,condition=r.condition,
                           mark_cg=measure,h=method(alpha[i]),l=method(beta[i]),diff=method(alpha[i])-method(beta[i])))
    return pd.DataFrame(records)

def evaluate(d,marks,scope,groups):
    rna=rnamatrix(d)
    cols,tracks=source_matrix(d)
    weights=[];rows=[];stats=[];signals=[];chroms=[];errors=[]
    schemes={}
    for mark in SPLIT_MARKS:
        for name in ['balanced','males','females']:
            w,info,failed=mkweights(d,mark,marks,name,rna)
            rows.append(info.assign(scope=scope))
            errors.extend([{**e,'scope':scope} for e in failed])
            schemes[f'{mark}_{name}']=w
    for (label,rule),sub in groups.groupby(['selection','rule']):
        if rule=='initial' and label!='all6':continue
        sub=sub.set_index('landmark').loc[d.landmark]
        keep=(sub.upper|sub.lower).to_numpy()
        q=d.loc[keep]
        design=design_forecast(q,'loc','e_me3_d')
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error',PerfectSeparationWarning)
                h,l,bal=weigh(sub.upper[keep],design)
        except (BalanceFailure,PerfectSeparationWarning) as exc:
            errors.append(dict(selection=label,mark='joint_'+rule,step=0,scope=scope,reason=str(exc)))
            continue
        w=np.zeros((len(d),2));w[keep]=np.c_[h,l]
        schemes[f'joint_{label}_{rule}']=w
    for comparison,w in schemes.items():
        h,l=w.T
        context=dict(scope=scope,contrast=comparison,upper_ess=1/(h@h),lower_ess=1/(l@l))
        weights.append(pd.DataFrame(dict(landmark=d.landmark,high=h,low=l)).assign(scope=scope,contrast=comparison))
        test,_=outcome_stats(cols,tracks,d.index,h,l)
        for k in test:
            stats.append(dict(**context,outcome='me3_'+k['window'],estimate=k['ratioD'],lower=k['ratio_low'],upper=k['ratio_high'],
                     pairs=4,minimum=k['minimum'],maximum=k['maximum']))
        v=rna[:,:,[2,4,5,6]]
        z=np.einsum('i,ijk->jk',h-l,v)
        stats.append(dict(**context,outcome='rna_held',**paired(z[1]-z[0])))
        signals.append(cpg(d,h,l).assign(**context))
        if comparison in ['joint_all6_reestimated','k36me2_balanced','k36me3_balanced']:
            chroms.append(estimates(d,h,l).assign(**context))
    return pd.concat(rows),pd.concat(weights),pd.DataFrame(stats),pd.concat(signals),pd.concat(chroms),errors

def main():
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout').reset_index(drop=True)
    m=assay_panels(d)
    u=m['k36me2']
    d['k36me2_d']=u[:,1].mean(axis=1)-u[:,0].mean(axis=1)
    d['k36me2_c']=u[:,0].mean(axis=1)
    v=contrasts('all',d,m)
    parts=[];fail=[]
    for label,keep in [('all',np.ones(len(d),bool)),('training',~d.held.to_numpy()),('holdout',d.held.to_numpy())]:
        print('starting',label)
        q=evaluate(d.loc[keep].reset_index(drop=True),{k:a[keep] for k,a in m.items()},label,v)
        parts.append(q[:-1]);fail+=q[-1]
    write(pd.DataFrame(fail,columns=['scope','selection','mark','step','reason']),TAB/'six_unsupported.tsv')
    for name,tables in zip(['splits','weights','outcomes','cg_libraries','chromosome'],zip(*parts)):
        x=pd.concat(tables,ignore_index=True)
        write(x,TAB/f'six_{name}.tsv.gz')
        if name=='splits':print(x.groupby(['scope','mark','selection'])[['chosen','held','other_held','me3','held_RNA']].mean().round(3))
        if name=='outcomes':
            print(x.query("outcome in ['me3_local','rna_held'] and scope=='all'").round(3).to_string(index=False))
        if name=='cg_libraries':
            y=x[x.stage.eq('adult')].groupby(['scope','contrast','mark_cg','batch','sex','condition'])['diff'].mean().unstack()
            y['change']=y.mutant-y.control
            z=y.reset_index().pivot(index=['scope','contrast','mark_cg'],columns=['batch','sex'],values='change')
            z.columns=['batch'+str(a)+'_'+b for a,b in z.columns]
            z['batch1']=(z.batch1_male+z.batch1_female)/2
            z['batch2']=(z.batch2_male+z.batch2_female)/2
            write(z.reset_index(),TAB/'six_cg_by_batch.tsv')
            print(z.loc['all'].round(3).to_string())
if __name__=='__main__':main()
