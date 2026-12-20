# research/reviews/synthesis_activity/code/sensitivity.py
"""Checks of cell specificity, rank invariance, local background, and read depth."""
import numpy as np
import pandas as pd
from common import AGE, HIST, counts,per_million, scaled, contrast, prior_weights, load, write, clean8, log_ratio
from bounds import limits
from curves import ranks
from history import measured


def prob(y,a,b):
    """Weighted Pr(high > low) + 0.5 Pr(tie), without expanding all pairs."""
    v=y.astype(np.int64)
    assert np.array_equal(v,y) and y.min()>=0
    h=np.bincount(v, weights=a)
    l=np.bincount(v, weights=b)
    return h@(l.cumsum()-.5*l)


def evaluate(y,a,b,m,meta,rank=True):
    keep=(a+b)>0
    a,b,y=a[keep],b[keep],y[keep]
    v,obs,lo,hi = measured(y,a,b,m,meta)
    ctrl=m.genotype.eq('ctrl').to_numpy()
    if rank:
        g=np.array([prob(w,a,b) for w in y.T])
        fit=contrast(g,m)
        v.update({'prob_ctrl':g[ctrl].mean(),'prob_mut':g[~ctrl].mean(),
                  'prob_diff':fit['delta'],'prob_lower':fit['lo'],'prob_upper':fit['hi']})
    return v


def matched(x,m,w):
    subsets=[]
    bins=[]
    balance=[]
    bg=[]
    thinning=[]
    access=pd.read_csv(HIST/'history_access_controls.tsv.gz',sep='\t').set_index('source_index')
    normal=pd.read_csv(HIST/'normal_lineage_scores.tsv.gz',sep='\t').set_index('source_index')
    atlas=x[x.panel.eq('lineage')].reset_index(drop=True)
    access=access.loc[atlas.source_index].reset_index()
    normal=normal.loc[atlas.source_index].reset_index()
    for z in [access,normal]:
        assert np.array_equal(z.center,atlas.center) and np.array_equal(z.chrom,atlas.chrom)
    # A one-CPM offset limits the effect of low counts in the smaller non-granule reference.
    ratio=lambda sex: (access[f'P63_{sex}_mature']+1.)/(access[f'P63_{sex}_other']+1.)
    sex=np.column_stack([ratio(s) for s in ['F','M']])
    choice={'all':np.ones(len(atlas),bool),
            'GC_both':sex.min(axis=1)>1.,
            'GC2_both':sex.min(axis=1)>2.,
            'GC3_both':sex.min(axis=1)>3.,
            'GC4_both':sex.min(axis=1)>4.,
            'other_both':sex.max(axis=1)<1.,
            'inconsistent':(sex.min(axis=1)<=1.)&(sex.max(axis=1)>=1.)}
    rng=np.random.default_rng(160031)
    for score in ['Frank','Zhao']:
        high,low=w[(score,'all_measured',-1,-1)]
        high=high[x.panel.eq('lineage')]
        low=low[x.panel.eq('lineage')]
        for sel,valid in choice.items():
            a,b=scaled(high*valid),scaled(low*valid)
            meta={'target':score,'subset':sel,'eligible':valid.sum()}
            for f in ['P63_mature','P63_other','P14_mature','P14_diff','P07_other',
                      'P07_mature','P07_prog','P07_diff','P14_other','Frank','Zhao','d4','d8','d14']:
                t=(access[f] if f in access else normal[f]).to_numpy()
                balance.append({**meta,'feature':f,'high':a@t,'low':b@t,
                                'diff':(a-b)@t,'smd':(a-b)@t/t.std()})
            if min(1/(a@a),1/(b@b))<100:
                subsets.append({**meta,'eff_high':1/(a@a),'eff_low':1/(b@b),'status':'too little support'})
                continue
            for age in AGE:
                for mark in ['ac','ub']:
                    mt=m[(m.age==age)&(m.mark==mark)].reset_index(drop=True)
                    yc=counts(atlas,mt)
                    for zone,y in [('center',yc),('flanks',counts(atlas,mt,outer=True))]:
                        v=evaluate(y,a,b,mt,{**meta,'age':age,'mark':mark,'zone':zone,'status':'ok'})
                        subsets.append(v)
        for age in AGE:
            ac=m[(m.age==age)&(m.mark=='ac')].reset_index(drop=True)
            for date in sorted(ac.date.unique()):
                mr=ac[(ac.date!=date)&ac.genotype.eq('ctrl')]
                test=ac[ac.date==date].reset_index(drop=True)
                lab=per_million(atlas,mr).mean(axis=1)
                q=ranks(lab,5)
                y=counts(atlas,test)
                for j in range(5):
                    a,b=scaled(high*(q==j)),scaled(low*(q==j))
                    meta=dict(target=score,age=age,date=date,rank=j+1,mean_rank_cpm=lab[q==j].mean())
                    if min(1/(a@a),1/(b@b))<100:
                        bins.append({**meta,'eff_high':1/(a@a),'eff_low':1/(b@b),'status':'too little support'})
                        continue
                    row=evaluate(y,a,b,test,{**meta,'status':'ok'},rank=False)
                    h,l=a@y,b@y
                    ctr=test.genotype.eq('ctrl').to_numpy()
                    row.update(dict(high_count_ctrl=h[ctr].mean(),low_count_ctrl=l[ctr].mean()))
                    bins.append(row)
            a,b=high,low
            keep=(a+b)>0
            y=counts(atlas,ac)
            far=counts(atlas,ac,outer=True)*(1001/16000)
            ctr=ac.genotype.eq('ctrl').to_numpy()
            for frac in [0,.25,.5,.75,1.]:
                net=y-frac*far
                # Clipping is a sensitivity check only. Raw aggregate subtraction is in context.tsv.
                clipped=np.maximum(net,0.)
                point=evaluate(clipped,a,b,ac,dict(age=age,target=score,fraction=frac),rank=False)
                zeros=net[keep]<=0
                point.update(dict(clip_ctrl=zeros[:,ctr].mean(),clip_mut=zeros[:,~ctr].mean()))
                bg.append(point)
            thinned = y[keep].astype(int)
            for depth in [1.,.5,.25]:
                norm=depth*ac.total.min()
                scale=norm/ac.total.to_numpy()
                assert scale.max()<=1.
                for j in range(64):
                    # Independent marginal subsampling by window. Overlapping windows are not independent
                    # biological replicates. These draws are not used to form confidence intervals.
                    obs=rng.binomial(thinned,scale)
                    meta=dict(age=age,target=score,iteration=j,depth=norm,proportion=depth)
                    thinning.append(evaluate(obs,a[keep],b[keep],ac,meta))
    print(write(subsets,'specificity.tsv').query("status=='ok' and zone=='center' and age=='adult'")[
        ['target','subset','mark','eff_high','eff_low','ctrl','mut','effect','hi_bound','gap_upper','prob_ctrl','prob_mut','prob_diff']].round(4).to_string(index=False))
    write(balance,'specificity_balance.tsv')
    print(write(bins,'quintiles.tsv')[['target','age','date','rank','eff_high','eff_low','ctrl','mut','effect','hi_bound','gap_upper']].round(4).to_string(index=False))
    print(write(bg,'flank_subtraction.tsv')[['target','age','fraction','ctrl','mut','effect','hi_bound','gap_upper','clip_ctrl','clip_mut']].round(4).to_string(index=False))
    thin=write(thinning,'thinning.tsv.gz')
    print(thin.groupby(['target','age','proportion'])[['effect','gap_upper','gap_lower','prob_diff']].agg(['min','mean','max']).round(4).to_string())


if __name__=='__main__':
    x,m=load()
    w=dict(prior_weights(x))
    matched(x,m,w)
