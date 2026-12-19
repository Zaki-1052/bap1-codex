# reviews/audit_primary/verify.py
"""Catch reportable sign, assignment, interval and denominator discrepancies."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from itertools import product
from unknown import bounds

ROOT=Path(__file__).resolve().parent


def data(filename):
    return pd.read_csv(ROOT/filename,sep='\t')


def ambiguity_example():
    # Four synthetic strand observations. Each has one modified call of
    # unknown type and one uncalled observation. The second pair reverses
    # the two written words, so shared assignment can constrain the range.
    w=np.array([[.2,-.2],[.5,-.5]])
    word=np.array([[1,2],[2,1]])
    z=np.array([[[3,1,5,3,9],[0,1,2,3,6]],[[1,1,3,3,7],[2,2,5,0,6]]])
    M,H,T,C,N=z.reshape(4,5).T
    for field,extra in product(['T','M','H','M_minus_halfT'],[False,True]):
        result=bounds({'s':w},{'s':z},word,field,extra)
        any_value=[]
        grouped=[]
        for u in product('MH',repeat=4):
            for e in product('MHC' if extra else 'C',repeat=4):
                m=M+(np.array(u)=='M')+(np.array(e)=='M')
                h=H+(np.array(u)=='H')+(np.array(e)=='H')
                counts={'T':m+h,'M':m,'H':h,'M_minus_halfT':.5*(m-h)}
                val=100*w.ravel()@(counts[field]/(N if extra else T+C))
                any_value.append(val)
                if u==u[::-1] and e==e[::-1]:
                    grouped.append(val)
        np.testing.assert_allclose([min(any_value),max(any_value),min(grouped),max(grouped)],
           [result[j] for j in ['lo','hi','motif_lo','motif_hi']],atol=1.e-9)
    print('Matched all unknown-type extrema against exact enumeration on a small constructed example.')


def verify():
    ambiguity_example()
    a=data('assignments.tsv')
    s=data('transfer.tsv').set_index(['mode','arm','label','item']).sort_index()
    v=['value','M1','M2','F1','F2']
    assert len(a)==96 and a.groupby(['mode','arm','label','pair']).size().eq(2).all()
    assert s.index.is_unique
    for mode,label in product(['core','common','raw'],['all','strong']):
        left,right,diff=[s.loc[mode,k,label] for k in ['KR','Ac','KR_minus_Ac']]
        np.testing.assert_allclose(diff[v],left[v]-right[v],atol=1.e-8)
        for arm,result in [('KR',left),('Ac',right)]:
            sub=a[(a['mode']==mode)&(a.arm==arm)&(a.label==label)]
            names=result.index
            assert sub[names].notna().all().all()
            per=sub.groupby('pair')[names].mean().T
            np.testing.assert_allclose(per[v[1:]],result[v[1:]],atol=1.e-8)
            if label=='strong':
                for k in ['T','M','H','EM']:
                    np.testing.assert_allclose(sub[k+'_d_fav']-sub[k+'_d_other'],sub[k+'_d_gap'],atol=1.e-8)
                    np.testing.assert_allclose((sub[k+'_d_fav']+sub[k+'_d_other'])/2,sub[k+'_d_mean'],atol=1.e-8)
            elif mode=='core':
                assert (result.loc[['T_d_slope','EM_d_slope'],v]<0).all().all()
                assert ((1 if arm=='Ac' else -1)*result.loc[['T_d_mean','EM_d_mean'],v]>0).all().all()
    print('Passed weighted contrasts, named pool, and side-to-gap identities.')
    u=data('unknown.tsv')
    assert len(u)==40 and (u.lo<=u.motif_lo).all() and (u.motif_hi<=u.hi).all()
    assert u[u.field!='M_minus_halfT'].hi.lt(0).all()
    print('Passed range assumptions.')
    b=data('balance.tsv')
    t=data('recount.tsv')
    print(t.groupby('mode')[['adult_KR','adult_Ac','difference']].mean().to_string())
    z=b[(b['mode']=='core')&(b.endpoint=='total_adult_ctrl')]
    assert len(z)==8
    print('Control level difference, maximal common monotone fitted gap, observed mutant gap')
    c=z.KR_mean.mean()-z.Ac_mean.mean()
    print(c,z.max_cdf_distance.mean()*100,c+t[t['mode']=='core'].difference.mean())
    x=data('agreement_sites.tsv')
    y=data('agreement.tsv')
    assert len(x)==8 and len(y)==34
    assert (x.both_negative+x.both_positive+x.opposed==x.no_tie).all()
    assert (x.no_tie+x.one_or_two_ties==x.sites).all()
    np.testing.assert_allclose((x.both_negative+x.both_positive)/x.no_tie,x.same_given_nonzero)
    for d in [1,3]:
        sub=y[y.depth==d].set_index('metric')
        np.testing.assert_allclose(sub['mean'],x[x.depth==d][sub.index].mean(),atol=1.e-8)
    print('Passed all denominator and averaging checks.')
    for file in sorted(ROOT.glob('*.py'))+sorted(ROOT.glob('*.tsv')):
        print(hashlib.sha256(file.read_bytes()).hexdigest(),file.name)


if __name__=='__main__':
    verify()
