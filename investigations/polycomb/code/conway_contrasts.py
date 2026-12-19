# investigations/polycomb/code/conway_contrasts.py
"""Transfer the conditional H3K36me2 question to public ESC knockout, rescue and cofactor profiles."""
from conway_matrix import *
from branches import weigh,BalanceFailure,PerfectSeparationWarning
import warnings

MASKS=['active_upper','active_all','intergenic_upper','intergenic_all','clean_all','active_calibrated']
def choose(p):
    d=p.d
    def upper(mask,y):
        v=np.median(y[mask&~d.held])
        return mask&(y>=v)
    gain=p.change('EV','ub').mean(axis=1)
    calibrated=p.change('EV','ub','rx')
    return dict(active_upper=upper(d.active,gain),active_all=d.active,
                intergenic_upper=upper(d.quiet,gain),intergenic_all=d.quiet,
                clean_all=~d.masked,active_calibrated=d.active&(calibrated>0).all(axis=1))

def design(p,method,which):
    if method=='raw':return pd.DataFrame(index=p.d.index)
    x=p.d[['gc_prop','cg_log','island','genic','coding','promoter','wt_ac','wt_me3','wt_ub']].astype(float).copy()
    first,second=CONTRASTS['EV']
    def add(cell,mark):
        high,low=p.terms(cell,mark)
        for j in range(high.shape[1]):
            # Balance arithmetic means for the ratio, and log means for the mean-log companion.
            k=f'{cell}_{mark}_{j}'
            x[k]=high[:,j]
            x[k+'_log']=low[:,j]
    for cell in [first,second]:
        add(cell,'ub')
    for cell in ['wt','clone1','clone2']:
        add(cell,'ac')
    add('wt','tri')
    for k in ['gc_prop','cg_log','wt_tri_0_log','wt_ac_0_log']:
        x[k+'_sq']=x[k]**2
    if method in ['input','initial','backgrounds']:
        for cell in [first,second,'wt']:add(cell,'input')
    if method in ['initial','backgrounds']:
        c=p.counts('vec_wt','di','cpm')[:,1-which]
        z=np.log2(p.counts('vec_wt','di','cpm',.5)[:,1-which])
        x['held_ctrl']=c;x['held_ctrl_log']=z;x['held_ctrl_log_sq']=z*z
    if method=='backgrounds':
        if p.phase not in ['aj','all']:raise ValueError('Requires the cofactor panels')
        cells=['wt','clone1','clone2','rescued','c91s','aj','ajb']
        if p.phase=='all':
            cells+=['tcf','tcfb','pcl','pclb']
        for cell in cells:
            add(cell,'ub')
    return pd.concat([x,pd.get_dummies(p.d.chrom,dtype=float,drop_first=True)],axis=1)

def assignments(p,populations,model):
    delta=p.change('EV','di')
    assert delta.shape==(len(p.d),2)
    for j in (0,1):
        fit=design(p,model,j)
        for name,mask in populations.items():
            idx=np.flatnonzero(mask)
            info=dict(mode=p.mode,width=p.width,selection=name,model=model,split=j+1,n=len(idx))
            a=delta[:,j]
            lo,hi=np.quantile(a[idx],[.25,.75])
            if hi<=lo:
                yield info,None,dict(failure='overlapping quartile cutoffs',cut1=lo,cut3=hi)
                continue
            low=mask&(a<=lo);high=mask&(a>=hi)
            use=low|high
            x=fit[use]
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',PerfectSeparationWarning)
                    h,l,bal=weigh(high[use],x)
            except (BalanceFailure,PerfectSeparationWarning) as exc:
                yield info,None,dict(failure=str(exc),cut1=lo,cut3=hi)
                continue
            w=np.zeros((len(p.d),2))
            w[use]=np.column_stack([h,l])
            q=w[:,0]-w[:,1]
            validation=delta[:,1-j]
            s=dict(upper=high.sum(),lower=low.sum(),ess_high=1/(h@h),ess_low=1/(l@l),
                max_smd=bal.weighted_smd.abs().max() if len(bal) else 0.,cut1=lo,cut3=hi,selection_contrast=q@a,
                repeat=q@validation,rho=spearmanr(a[idx],validation[idx]).statistic,
                held_independent=model not in ['initial','backgrounds'],
                repeat_high_positive=(validation[high]>0).sum(),repeat_low_positive=(validation[low]>0).sum(),
                ub_change=q@p.change('EV','ub').mean(axis=1))
            yield info,w,s

def weights(p,models,scopes):
    selected=choose(p)
    out={};details=[];sites=[]
    for method in models:
        group={k:selected[k] for k in scopes}
        if method=='backgrounds':group={k:v for k,v in group.items() if k in ['active_upper','intergenic_upper']}
        for info,w,s in assignments(p,group,method):
            details.append({**info,**s})
            if w is None:continue
            key=(info['selection'],method)
            out.setdefault(key,[]).append(w)
            if method in ['local','backgrounds'] and info['selection'] in ['active_upper','intergenic_upper']:
                j=np.flatnonzero(w.sum(axis=1)>0)
                sites.append(pd.DataFrame(dict(**info,row=j,high=w[j,0],low=w[j,1])))
    z={k:np.mean(v,axis=0) for k,v in out.items() if len(v)==2}
    return z,pd.DataFrame(details),pd.concat(sites,ignore_index=True)

def statistic(y,cls,labels,log_ratio=True):
    # Weighted mean in each arm, both in all windows and after deleting each chromosome.
    # Deletion leaves the assignment and fitted weights fixed.
    h,l=cls.T
    np.testing.assert_allclose([h.sum(),l.sum()],[1.,1.])
    a=h@y;b=l@y
    n=int(labels.max())+1
    def deletion(w):
        totals=np.zeros((n,y.shape[1]))
        np.add.at(totals,labels,w[:,None]*y)
        mass=np.bincount(labels,weights=w)
        assert mass.max()<1.-1.e-9
        return (w@y-totals)/(1-mass[:,None])
    u=deletion(h);v=deletion(l)
    if log_ratio:
        if min(a.min(),b.min(),u.min(),v.min())<=0:raise BalanceFailure('zero weighted mean after omission')
        observed=np.log2(a/b);deleted=np.log2(u/v)
    else:observed=a-b;deleted=u-v
    return observed,deleted,a,b

def outcome(p,w,subset,key):
    # All signal vectors use the same windows and underlying weight fits for comparisons across backgrounds.
    j=np.flatnonzero(subset&(w.sum(axis=1)>0))
    z=w[j].copy()
    if z.sum(axis=0).min()<=0:raise BalanceFailure('zero assignment support')
    mass=z.sum(axis=0)
    z/=mass
    chrom,ids=np.unique(p.d.chrom.to_numpy()[j],return_inverse=True)
    if len(chrom)<5 or (z>0).sum(axis=0).min()<10:raise BalanceFailure('fewer than 5 chromosomes or 10 sites in an arm')
    if max(np.bincount(ids,weights=v).max() for v in z.T)>.85:raise BalanceFailure('one chromosome has >85 percent of weight')
    arms=dict(n_site=len(j),n_chr=len(chrom),n_upper=(z[:,0]>0).sum(),n_lower=(z[:,1]>0).sum(),
              ess_upper=1/(z[:,0]@z[:,0]),ess_lower=1/(z[:,1]@z[:,1]),mass_upper=mass[0],mass_lower=mass[1])
    estimates=[];libraries=[]
    if not np.isfinite(p.meta.rx_factor).all():raise ValueError('Missing spike calibration')
    calibrated=p.raw[j]*p.meta.rx_factor.to_numpy()
    metrics={'ratio':statistic(p.raw[j],z,ids),'meanlog':statistic(p.log[j],z,ids,False),
             'rx_difference':statistic(calibrated,z,ids,False)}
    for mode,(obs,omit,h,l) in metrics.items():
        for i,r in p.meta.iterrows():
            libraries.append(dict(**key,summary=mode,gsm=r.gsm,mark=r.mark,cell=r.cell,rep=r.rep,
                         high=h[i],low=l[i],contrast=obs[i]))
        for mark in ['tri','ub','di','ac','input']:
            effects={}
            def add(name,delta,drop):
                low,high=delete_bounds(delta,drop)
                estimates.append(dict(**key,**arms,mark=mark,summary=mode,contrast=name,estimate=delta,
                     chr_low=low,chr_high=high,min_delete=drop.min(),max_delete=drop.max()))
                effects[name]=(delta,drop)
            for name,(a,b) in CONTRASTS.items():
                if not (p.available(a,mark) and p.available(b,mark)):continue
                x=p.names(a,mark).index.to_numpy()
                y=p.names(b,mark).index.to_numpy()
                assert len(x)==len(y)
                delta=obs[y]-obs[x];drop=omit[:,y]-omit[:,x]
                if len(x)>1:
                    for k in range(len(x)):add(name+'_'+str(k+1),delta[k],drop[:,k])
                add(name,delta.mean(),drop.mean(axis=1))
            def combine(name,first,second,a,b):
                if not (first in effects and second in effects):return
                u,v=effects[first];x,y=effects[second]
                add(name,a*u+b*x,a*v+b*y)
            combine('E14','clone1','clone2',.5,.5)
            combine('AJ_minus_E14','AJ','E14',1,-1)
            combine('AJ_minus_EV','AJ','EV',1,-1)
            combine('PCL_minus_TCF','PCL','TCF',1,-1)
            combine('AJ_vs_PCL','AJ_minus_E14','PCL_minus_TCF',1,-1)
            combine('rescue_minus_EV','rescue','EV',1,-1)
    return estimates,libraries

def report(phase,width,mode):
    p=Panel(phase,width,mode)
    masks=MASKS if mode=='all' else ['active_upper','intergenic_upper']
    models=['raw','local','input','initial']
    if phase in ['aj','all']:models+=['backgrounds']
    if mode!='all':models=['local','input']
    fitted,details,sites=weights(p,models,masks)
    tag=f'conway_{phase}_{width}_{mode}'
    write(details,TAB/f'{tag}_assignments.tsv')
    write(sites,TAB/f'{tag}_sites.tsv.gz')
    print(details.groupby(['selection','model']).agg(n=('n','mean'),held=('repeat','mean'),rho=('rho','mean'),
                      upper=('ess_high','mean'),lower=('ess_low','mean')).round(4).to_string(),flush=True)
    rows=[];libs=[];excluded=[]
    allgroups={'all':np.ones(len(p.d),bool),'previous_5':p.d.held.to_numpy(),'other_14':~p.d.held.to_numpy()}
    for (name,model),w in fitted.items():
        panels=allgroups if width==50 and mode=='all' and model in ['local','input','backgrounds'] else {'all':allgroups['all']}
        for scope,use in panels.items():
            key=dict(phase=phase,width=width,mode=mode,population=scope,selection=name,model=model)
            try:z,y=outcome(p,w,use,key)
            except BalanceFailure as e:
                excluded.append({**key,'reason':str(e)})
                continue
            rows+=z;libs+=y
    effects=pd.DataFrame(rows)
    write(effects,TAB/f'{tag}_effects.tsv.gz')
    write(pd.DataFrame(libs),TAB/f'{tag}_samples.tsv.gz')
    write(pd.DataFrame(excluded,columns=['phase','width','mode','population','selection','model','reason']),
          TAB/f'{tag}_unsupported.tsv')
    main=effects[effects.population.eq('all')&effects.mark.eq('tri')&effects.summary.eq('ratio')]
    print(main.pivot(index=['selection','model'],columns='contrast',values='estimate').round(3).to_string(),flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('phase',choices=['first','rescue','all'])
    a.add_argument('width',type=int,choices=[5,25,50,100])
    a.add_argument('mode',choices=METHODS)
    x=a.parse_args()
    report(x.phase,x.width,x.mode)
