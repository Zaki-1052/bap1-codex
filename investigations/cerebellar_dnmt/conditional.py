# investigations/cerebellar_dnmt/conditional.py
"""A conditional diagnostic for effects of the large reduction in T on strand allocation."""
from study import *
from collections import defaultdict
import statsmodels.api as sm
from importlib.metadata import version


def fit(x,table):
    plus,minus=table[:,1],table[:,2]
    valid=plus+minus>0
    assert min(plus.sum(),minus.sum())>=8 and (plus+minus).sum()>=35
    obs=np.column_stack([plus[valid],minus[valid]])
    model=sm.GLM(obs,x[valid],family=sm.families.Binomial())
    result=model.fit(maxiter=100,tol=1.e-10)
    assert result.converged and np.max(np.abs(result.params))<10
    assert np.linalg.cond(model.hessian(result.params))<1.e5
    assert np.linalg.norm(model.score(result.params),np.inf)<1.e-6
    return np.r_[100*obs.sum()/table[:,0].sum(),result.params/np.log(2)]


def main():
    print('statsmodels',version('statsmodels'))
    stats=defaultdict(list)
    delta,_=score_table()
    x=np.column_stack([np.ones(len(delta)),delta])
    for chrom,d in data():
        for j,sample in enumerate(LIBS):
            one=(d['g'][:,j,:,1]==1).all(axis=1)
            for group,screen,sel in groups(d):
                if group not in ['gain','stable']:continue
                use=one&sel
                a,b=d['g'][use,j,:,0].T
                codes=d['code'][use]
                stats[group,sample,screen].append(np.column_stack([np.bincount(k,minlength=len(x))
                         for k in [codes,codes[a>b],codes[a<b]]]))
    fit_by_screen={};counts=[]
    for (g,name,s),values in stats.items():
        table=omissions(np.stack(values))
        n,p,q=table[0].sum(0)
        counts.append(dict(group=g,sample=name,screen=s,dyads=n,discordant=p+q,plus_only=p,minus_only=q))
        fit_by_screen[g,name,s]=np.stack([fit(x,a) for a in table])
    support=pd.DataFrame(counts)
    direct=read(OUT/'support.tsv.gz',dtype={'screen':str}).query("mode=='unit_pair'")
    merged=support.merge(direct,on=['group','sample','screen'],validate='1:1')
    assert len(merged)==len(support) and (merged.dyads_x==merged.dyads_y).all()
    write(support,OUT/'allocation_counts.tsv')
    estimates={}
    for g in ['gain','stable']:
        for name in LIBS:
            estimates[g,name]=np.stack([fit_by_screen[g,name,key] for key in SCREENS])
        estimates[g,'control']=(estimates[g,LIBS[0]]+estimates[g,LIBS[1]])/2
        estimates[g,'deletion']=(estimates[g,LIBS[2]]+estimates[g,LIBS[3]])/2
        estimates[g,'difference']=estimates[g,'deletion']-estimates[g,'control']
    for name in LIBS+['control','deletion','difference']:
        estimates['gain_minus_stable',name]=estimates['gain',name]-estimates['stable',name]
    results=pd.DataFrame([dict(group=g,sample=name,metric=key,**summary(v[:,:,k]))
          for (g,name),v in estimates.items() for k,key in enumerate(['discordant_pct',*COEFS[:5]])])
    write(results,OUT/'allocation.tsv',float_format='%.10g')
    print(results.query("metric in ['discordant_pct','A'] and (group=='gain' or sample=='difference')").round(4).to_string(index=False))


if __name__=='__main__':main()
