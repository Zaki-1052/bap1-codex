# research/reviews/synthesis_activity/code/transfer.py
"""Fit simple response shapes away from all three test sets and transfer to their contrasts."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from common import AGE,load,labels,counts,per_million,clean8,contrast,prior_weights,scaled,log_ratio,write
from curves import ranks,center_log


def separate(x,targets,margin):
    keep=x.panel.eq('frank').to_numpy()
    for chrom,j in x.groupby('chrom').indices.items():
        p=x.center.to_numpy()[j]
        select=np.sort(p[targets[j]])
        hit = (select.searchsorted(p+margin+1)>select.searchsorted(p-margin))
        keep[j[hit]]=False
    assert not (keep & targets).any()
    return keep


def fit_y(dat,p,kind):
    y=dat['control']/dat['scale']
    if kind=='power':
        return (y**p).mean(axis=1)
    if kind=='constant_floor':
        return (1.-p)+p*y.mean(axis=1)
    raise ValueError(kind)


def residual(dat,p,kind):
    pred=fit_y(dat,p,kind)
    rank=dat['q']
    means=np.bincount(rank,weights=pred)/np.bincount(rank)
    raw=dat['outcome'].mean(axis=1)
    observed=np.bincount(rank,weights=raw)/np.bincount(rank)
    return center_log(means)-center_log(observed)


def fit_model(datasets,kind):
    def objective(p):
        return np.mean([np.mean(residual(d,p,kind)**2) for d in datasets])
    # p=0 makes all signals constant. For power, a positive p maps only exact zeros to zero.
    trial=minimize_scalar(objective,bounds=(1.e-5,1.),method='bounded',options={'xatol':1.e-9})
    if not trial.success: raise RuntimeError(trial.message)
    return min([0.,trial.x,1.],key=objective)


def transfer(x,m,w):
    use={t:ws for (t,model,c,h),ws in w.items() if (t=='FrankPeaks' or model=='all_measured')}
    assert len(use)==3
    challenge=np.logical_or.reduce([(a+b)>0 for a,b in use.values()])
    rows=[]
    fits=[]
    for margin in [2000,100000]:
        train=separate(x,challenge,margin)
        if train.sum()<5000:raise RuntimeError('Insufficient training loci')
        cases=[]
        for age in AGE:
            ac=m[(m.mark=='ac')&(m.age==age)].reset_index(drop=True)
            for date in ac.date.unique():
                rankset=ac[(ac.date!=date)&(ac.genotype=='ctrl')]
                q=ranks(per_million(x.loc[train],rankset).mean(axis=1),10)
                mt=ac[ac.date==date]
                n=per_million(x,mt)
                y=n[:,mt.genotype=='mut']
                z=n[:,mt.genotype=='ctrl']
                scale=z[train].mean()
                cases.append(dict(age=age,date=date,control=z[train],outcome=y[train],
                                  scale=scale,q=q,control_all=z,outcome_all=y))
        for kind in ['power','constant_floor']:
            for dat in cases:
                for level,train_set in [('common',cases),('age',[d for d in cases if d['age']==dat['age']]),
                                        ('date',[dat]),('other_age',[d for d in cases if d['age']!=dat['age']])]:
                    p=fit_model(train_set,kind)
                    z=dat['control_all']
                    y=dat['outcome_all']
                    centered=z/dat['scale']
                    pred=centered**p if kind=='power' else (1-p)+p*centered
                    rmse=np.sqrt(np.mean(residual(dat,p,kind)**2))
                    meta=dict(age=dat['age'],date=dat['date'],n_train=train.sum(),clearance=margin,
                              n_lib=len(y.T),fit=level,curve=kind,parameter=p,train_rmse=rmse)
                    fits.append(meta)
                    for target,(a,b) in use.items():
                        obs=log_ratio(y,a,b).mean()
                        ctl=log_ratio(z,a,b).mean()
                        fc=log_ratio(pred,a,b).mean()
                        rows.append({**meta,'target':target,'ctrl':ctl,'mut':obs,'pred':fc,
                                     'pred_delta':fc-ctl,'delta':obs-ctl,'residual':obs-fc})
    write(fits,'training.tsv')
    z=write(rows,'transfer.tsv')
    s=[]
    for keys,g in z.groupby(['age','target','curve','clearance','fit']):
        stat={k:np.average(g[k],weights=g.n_lib) for k in ['ctrl','mut','pred','pred_delta','delta','residual']}
        s.append(dict(zip(['age','target','curve','clearance','fit'],keys),**stat,
                      min_date=g.residual.min(),max_date=g.residual.max()))
    df=write(s,'transfer_summary.tsv')
    print(df[df.clearance==2000].round(4).to_string(index=False))
    print('Training regions',z.groupby('clearance').n_train.mean())


def direction(x,m,w):
    vals=[]
    summaries=[]
    # Distinguish preferential preservation from an absolute rise. Total-per-nucleus signal remains unknown.
    for (target,model,c,h),(a,b) in w.items():
        if c!=-1 or (model!='all_measured' and target!='FrankPeaks'):continue
        for (age,mark),mt in m.groupby(['age','mark']):
            for signal in ['center','outside']:
                n=per_million(x,mt,outer=signal=='outside')
                for g,weight in [('high',a),('low',b)]:
                    v=np.log2(weight@n)
                    meta=dict(target=target,age=age,mark=mark,zone=signal,group=g)
                    summaries.append({**meta,'ctrl_cpm':2**v[mt.genotype=='ctrl'].mean(),
                                      'mut_cpm':2**v[mt.genotype=='mut'].mean(),**contrast(v,mt)})
                    for val,r in zip(v,mt.itertuples()):
                        vals.append({**meta,'sample':r.sample,'genotype':r.genotype,'date':r.date,'log2_cpm':val})
    write(vals,'amounts_library.tsv')
    print(write(summaries,'amounts.tsv').query('zone=="center" or (zone=="outside" and mark=="ub")').round(4).to_string(index=False))


if __name__=='__main__':
    x,m=load()
    w=dict(prior_weights(x))
    transfer(x,m,w)
    direction(x,m,w)
