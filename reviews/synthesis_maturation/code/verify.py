# reviews/synthesis_maturation/code/verify.py
"""Check the figure and principal contrasts from the downloaded tables. Read only."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
D=Path(__file__).resolve().parents[1]
BASE=D/'results'
def get(name):return pd.read_csv(BASE/name,sep='\t')
def agree(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=1e-7)
def profiles():
    v=get('extended_levels.tsv')
    s=get('figure_samples.tsv').set_index(['profile','pool'])
    f=get('figure_values.tsv').set_index(['profile','metric'])
    e=get('extended_changes.tsv').set_index(['term','metric'])
    core=v[v.band=='core'].set_index(['assignment','arm'])
    outer=v[v.band=='outer'].set_index(['assignment','arm'])
    ages=['P7','P21','Granule','weeks7a','weeks7b','weeks79a','weeks79b','P12_C','adult_C']
    assert len(core)==16 and core.index.equals(outer.index)
    expected={}
    for col in [*ages,'P12_M','adult_M']:
        name=col[:-1] if col.startswith('weeks') else col
        x=core[col].unstack()
        y=outer[col].unstack()
        x['core']=x.Ac-x.KR
        x['outer']=y.Ac-y.KR
        x['D']=x.core-x.outer
        expected[col]=x.D
        for sc in x.index:
            if col[:4]=='P12_':
                pool=sc[3]+str(3-int(sc[1]))
            elif col[:6]=='adult_':
                pool=sc[3]+str(3-int(sc[2]))
            else:pool=col
            x.loc[sc,'pool']=pool
        for pool,u in x.groupby('pool'):
            agree(u[['core','outer','D','KR','Ac']].mean().values,s.loc[(name,pool),['core','outer','D','KR','Ac']].values)
    for (name,metric),r in f.iterrows():
        agree(s.loc[name,metric].mean(),r['mean'])
    for metric in ['core','outer','KR','Ac','D']:
        a=f.at[('adult_M',metric),'mean']-f.at[('adult_C',metric),'mean']
        b=f.at[('P12_M',metric),'mean']-f.at[('P12_C',metric),'mean']
        for k,t in [('adult',a),('early',b),('interaction',a-b)]:
            agree(t,e.at[(k,metric),'mean'])
    ref=pd.DataFrame(expected)
    delta=(ref.adult_M-ref.adult_C).mean()
    allowed=(ref[ages].max(1)-ref[ages].min(1)).mean()
    bounds=get('extended_bounds.tsv').set_index('profile')
    agree(allowed,bounds.at['maximum_exchange','mean'])
    agree(delta-allowed,bounds.at['excess','mean'])
    print('All sample means, figure values and changes recovered',delta,allowed)
    return v
def bounds():
    for mode in ['cg','cac']:
        x=get(mode+'_assignments.tsv.gz')
        old=get(mode+'_bounds.tsv').set_index(['support','panel','ref','arm','band','metric'])
        n=0
        for k,v in x.groupby(['support','panel','ref','arm','band']):
            assert len(v)==8
            a=v.observed.mean()
            b=v.span.mean()
            for m,y in [('observed',a),('span',b),('excess',abs(a)-b)]:
                agree(old.at[k+(m,),'mean'],y)
                n+=1
        print(mode,'assignment checks',n)
def intervals():
    # Independent bootstrap expressed with ordinary array indexing.
    q=get('extended_sums.tsv.gz')
    ages=['P7','P21','Granule','weeks7a','weeks7b','weeks79a','weeks79b','P12_C','adult_C']
    all_names=ages+['adult_M']
    d=np.random.default_rng(786881).multinomial(19,[1/19]*19,size=5000)
    means=[]
    for screen,t in q.groupby('assignment'):
        score=np.zeros((len(d),len(all_names)))
        for g,sg in [('KR',-1),('Ac',1)]:
            for z,sz in [('core',1),('outer',-1)]:
                y=t[(t.arm==g)&(t.band==z)].sort_values('chrom')
                raw=y[all_names].values
                w=y.weight.values
                assert np.array_equal(y.chrom,np.arange(1,20)) and np.min(d@w)>0
                score+=sg*sz*(d@raw)/(d@w)[:,None]
        means.append(score)
    dd=np.stack(means)
    obs=(dd[:,:,-1]-dd[:,:,-2]).mean(0)
    extent=np.ptp(dd[:,:,:-1],axis=2).mean(0)
    b=get('extended_bounds.tsv').set_index('profile')
    for k,x in [('adult_effect',obs),('maximum_exchange',extent),('excess',obs-extent)]:
        agree(b.loc[k,['lo','hi']].to_numpy(),np.percentile(x,[2.5,97.5]))
    print('All three extended intervals reproduced')
def conditional():
    q=get('conditional_assignments.tsv')
    a=get('conditional.tsv').set_index(['bands','threshold','selection','arm','column'])
    n=0
    for k,v in q.groupby(['bands','threshold','selection','arm']):
        assert v.assignment.nunique()==len(v)==8
        for term in ['core_effect','mid_effect','outer_effect','outer_development','core_development']:
            agree(v[term].mean(),a.at[k+(term,),'mean'])
            n+=1
    print('Conditional estimates recovered',n)
if __name__=='__main__':
    print(sys.version,np.__version__,pd.__version__)
    profiles()
    bounds()
    intervals()
    conditional()
