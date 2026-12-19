# reviews/audit_primary/unknown.py
"""Finite extreme ranges conditional on measured site membership and fixed counts."""
from inputs import read_panel, save, screens, tsv
import numpy as np
import pandas as pd
from itertools import product


def leverage(sites,lib,n,x,rule,label):
    # Compute only the desired coefficient by orthogonal projection. Combine
    # repeated screens before optimizing over unknown calls in a given library.
    weights={k:np.zeros(len(sites)) for k in lib.index[lib.stage=='adult']}
    usable=np.minimum.reduce([depth.min(1) for depth in n.values()])
    for screen,sex,ids in screens(lib):
        for k,sgn in zip(ids,[-1,1]):
            depth=n[k].min(1) if rule=='each1' else usable
            keep=sites['tail'].values & sites['gain'+screen].values & (depth>=int(rule[-1]))
            if label=='A':
                others=np.delete(x[keep],1,axis=1)
                a=x[keep,1]
                resid=a-others@np.linalg.lstsq(others,a,rcond=None)[0]
                influence=resid/(resid@resid)
                np.testing.assert_allclose(x[keep].T@influence,np.eye(7)[1],atol=1e-10)
            elif label=='strong':
                keep &= (abs(x[:,1])>=2)
                influence=np.sign(x[keep,1])/keep.sum()
            else:
                raise ValueError(label)
            weights[k][keep]+=sgn*influence/8
    return {k:np.column_stack([v,-v]) for k,v in weights.items()}


def bounds(weights,evo,word,field,include_unavailable):
    # score contributed by a true M, H, unmodified C. Untyped modified calls
    # range over M/H only. Extra num_total calls range over all three types.
    m,h,c={'T':(1.,1.,0.),'M':(1.,0.,0.),'H':(0.,1.,0.),
           'M_minus_halfT':(.5,-.5,0.)}[field]
    orig=center=radius=0.
    motif=np.zeros((2,4096))
    count=ambiguous=extra=0
    for k,w in weights.items():
        take=w!=0
        coef=100*w[take]
        M,H,S,C,N=evo[k][take].T
        U=S-M-H
        E=N-S-C
        count+=int((S+C).sum())
        ambiguous+=int(U.sum())
        extra+=int(E.sum())
        assert np.all(S+C>0)
        obs={'T':S,'M':M,'H':H,'M_minus_halfT':M-.5*S}[field]
        orig+=coef@(obs/(S+C))
        # Independent adversarial assignment per strand, site, sample.
        v=coef/(N if include_unavailable else S+C)
        if not include_unavailable:
            E=np.zeros_like(E)
        low=min(m,h)*U+min(m,h,c)*E
        high=max(m,h)*U+max(m,h,c)*E
        center+=v@(m*M+h*H+c*C+.5*(low+high))
        radius+=abs(v)@(.5*(high-low))
        # Restricted optimizer shares the assignment across all samples
        # and sites with identical oriented 8-mer, by unknown type.
        for i,(q,delta) in enumerate([(U,abs(m-h)),(E,max(m,h,c)-min(m,h,c))]):
            motif[i]+=np.bincount(word[take],weights=v*q*.5*delta,minlength=4096)
    r=np.abs(motif).sum()
    assert r<=radius+1.e-8
    return dict(measured=orig,lo=center-radius,hi=center+radius,
                motif_lo=center-r,motif_hi=center+r,callable=count,untyped=ambiguous,extra=extra)


def run():
    sites,lib,evo,n,em,x=read_panel()
    slopes=tsv('evoc_strands/results/estimates.tsv.gz')
    gaps=tsv('evoc_strands/results/rates.tsv.gz')
    # Compute reverse-complement index independently with base-4 arithmetic.
    rc=np.zeros(4096,int)
    for j in range(6):
        rc=4*rc+(3-(np.arange(4096)//(4**j))%4)
    assert np.all(rc[rc]==np.arange(4096))
    word=np.column_stack([sites.code,rc[sites.code]])
    rows=[]
    for rule,label in product(['each1','all1','all3'],['A','strong']):
        if rule=='each1' and label=='strong':
            continue
        w=leverage(sites,lib,n,x,rule,label)
        ref=(slopes.query("group=='gain' and contrast=='adult' and rule==@rule and term=='A'").set_index('field')
             if label=='A' else gaps.query("group=='gain' and effect=='adult' and rule==@rule and side=='gap' and method=='strong'").set_index('chemical'))
        for field,extended in product(['T','M','H','M_minus_halfT'],[False,True]):
            result=bounds(w,evo,word,field,extended)
            np.testing.assert_allclose(result['measured'],ref.at[field,'value'],atol=1e-9)
            if not extended:
                assert result['lo']-1e-9<=result['measured']<=result['hi']+1e-9
            rows.append(dict(rule=rule,label=label,field=field,extra_included=extended,**result))
    all_results=pd.DataFrame(rows)
    print(all_results.round(4).to_string(index=False))
    save(all_results,'unknown.tsv')


if __name__=='__main__':
    run()
