# reviews/strand_audit/asymmetry.py
"""Compare strand coverage bias and modification using a common direction and odds units."""
import numpy as np
from models import load,save,fit,report,X,model_defs,features

def contrasts(dat,analysis):
    for prefix in ['c','m']:
        # For a given motif, each strand can contribute one coverage event or zero.
        w=dat[prefix+'strand']
        y=(w+dat[prefix+'asym'])/2
        if analysis=='odds_missing':
            # Condition on exactly one strand covered.
            y=y-dat[prefix+'both']
            w=w-2*dat[prefix+'both']
        if analysis=='odds_mod':
            y=dat[prefix+'both10']
            w=y+dat[prefix+'both01']
        assert min(y.min(),(w-y).min())>=-1e-6
        yield w,y

def main():
    out=[]
    both=[]
    for label,dat in load().items():
        b,group=label.split('_',1)
        if group not in ['gain','matched','loss']:continue
        for name in ['joint','A','bases']:
            storage={}
            for analysis in ['odds_coverage','odds_missing','odds_mod']:
                coeff=[]
                for w,y in contrasts(dat,analysis):
                    wt=w.sum(0)
                    yt=y.sum(0)
                    coeff.append(np.stack([fit(wt-a,yt-b,name,True) for a,b in zip([0,*w],[0,*y])]))
                storage[analysis]=np.stack(coeff)
            for analysis,coef in storage.items():
                for k,j in enumerate(model_defs[name]):
                    meta=dict(pair=b,group=group,model=name,term=features[j],outcome=analysis,
                              control=coef[0,0,k],mutant=coef[1,0,k])
                    out.append(report(meta,coef[1,:,k]-coef[0,:,k]))
        for prefix in ['c','m']:
            actual=dat[prefix+'both'].sum()
            potential=dat['grid'].sum()
            both.append(dict(pair=b,group=group,sample=prefix,support=potential,both=actual,
                             pct=100*actual/potential,
                             one_each=dat[prefix+'one'].sum(),mean_mod=dat[prefix+'bothtotal'].sum()/actual,
                             discord=(dat[prefix+'both10'].sum()+dat[prefix+'both01'].sum())/actual,
                             shared_plus=dat['plus'].sum(),shared_minus=dat['minus'].sum()))
    save('coverage',out)
    save('support',both)
if __name__=='__main__':main()
