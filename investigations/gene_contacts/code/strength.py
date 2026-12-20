# investigations/gene_contacts/code/strength.py
"""Compare the chemistry contrasts directly, with disjoint biological samples at the two ends."""
from similarity import load, weights, preferences, vote, estimate, counts, summarize
from inputs import TARGET,AUTOS,save,read,TRACK
from scipy.stats import t as student
import pandas as pd
import numpy as np
from itertools import combinations
import sys


def grid(t):
    d=read(TARGET/'grid.parquet')
    d['bin']=d.start//5000
    ix=pd.MultiIndex.from_frame(d[['chrom','bin']])
    pos=np.column_stack([ix.get_indexer(pd.MultiIndex.from_frame(t[['chrom',tag]]))
                         for tag in ['center','same','other']])
    assert pos.min()>=0
    assert np.array_equal(d.gene.to_numpy()[pos[:,0]],t.focal)
    assert np.array_equal(d.gene.to_numpy()[pos[:,1]],t.focal)
    assert np.array_equal(d.gene.to_numpy()[pos[:,2]],t.partner)
    return d,pos


def masks(q,full=True):
    # The same/other ratio is defined on mean O/E. Zeros need no pseudocount for comparisons.
    early,adult=vote(q.mean(2)).T
    out={'all':np.ones(len(early),bool),'same':early>0,'other':early<0,
         'both_same':(early>0)&(adult>0),'both_other':(early<0)&(adult<0),
         'P13_same15':early>.2,'P13_other15':early<-.2,
         'both_same15':(early>.2)&(adult>.2),'both_other15':(early<-.2)&(adult<-.2)}
    if full:
        for i,(lo,hi) in enumerate([(-1.1,-1/3),(-1/3,-.2),(-.2,0),(0,.2),(.2,1/3),(1/3,1.1)]):
            out['range'+str(i)]=(early>lo)&(early<=hi)
        out['adult_same']=adult>0
        out['adult_other']=adult<0
        out['adult_same15']=adult>.2
        out['adult_other15']=adult<-.2
    return out


def paired_grams(z,c,w):
    """Products between B1 and B2 for focal, same-gene and other-gene positions.

    Center separately per offset and batch. Site and gene sharing stay on one chromosome.
    """
    left,right=z[:,:,0],z[:,:,1]
    u=np.column_stack([np.ones(len(z)),left,right,(left[:,:,None]*right[:,None,:]).reshape(len(z),9)])
    moments=np.stack([np.bincount(c,weights=w*col,minlength=20)[1:] for col in u.T],axis=1)
    total=moments.sum(0)
    av=np.vstack([total,total-moments[moments[:,0]>0]])
    av/=av[:,:1]
    g=av[:,7:].reshape(-1,3,3)-av[:,1:4,None]*av[:,None,4:7]
    return .5*(g+g.transpose(0,2,1))


def common_signal(z,c,w):
    g=paired_grams(z,c,w)
    labels=['focal','same','other']
    ans={}
    for i,k in enumerate(labels):
        ans[k+'_var']=g[:,i,i]
    ans['same_cov']=g[:,0,1]
    ans['other_cov']=g[:,0,2]
    ans['cov_gap']=g[:,0,1]-g[:,0,2]
    if (np.linalg.eigvalsh(g)>0).all():
        r=g/np.sqrt(np.diagonal(g,axis1=1,axis2=2)[:,:,None]*np.diagonal(g,axis1=1,axis2=2)[:,None,:])
        ans['rep_same']=r[:,0,1]
        ans['rep_other']=r[:,0,2]
        ans['rep_gap']=r[:,0,1]-r[:,0,2]
    return ans


def from_arrays(z,c,w):
    ms=[]
    for j in [0,1]:
        values=np.column_stack([z[:,0,j],z[:,1:,1-j]])
        ms.append(estimate(values,c,w))
    mat=np.mean(ms,axis=0)
    out={k:mat[:,j] for j,k in enumerate(['rho_same','rho_other','rho_gap','closer','err_same',
               'err_other','err_gap','scaled','sd_same','sd_other','r_same','r_other','r_gap'])}
    return {**out,**common_signal(z,c,w)}


def interval(v):
    n=len(v)-1
    assert n>=8 and np.isfinite(v).all()
    h=np.sqrt(n-1)*np.std(v[1:])*student.ppf(.975,n-1)
    return v[0],v[0]-h,v[0]+h


def contrast(t,v,ok,scope,store):
    c=t.cc.to_numpy()[ok]
    genes=t.focal.to_numpy()[ok]
    nc=np.unique(c).size
    ng=np.unique(genes).size
    if ng<40 or nc<10:
        return {}
    w=weights(genes)
    metrics={k:from_arrays(z[ok],c,w) for k,z in v.items()}
    combos=[('F','T'),('H','T'),('H','M')]
    for a,b in combos:
        if a in metrics and b in metrics:
            # Only compare unit-free differences, not variances of different quantities.
            metrics[a+'-'+b]={k:metrics[a][k]-metrics[b][k] for k in
                    ['rho_gap','closer','r_gap','scaled','rep_gap'] if k in metrics[a] and k in metrics[b]}
    for term,g in metrics.items():
        for key,vec in g.items():
            store.append([*scope,len(c),ng,nc,term,key,*interval(vec)])
    return metrics


def exact_rank(z,c,w):
    """Recompute the weighted midranks after each omission on the same genes."""
    ids=np.r_[0,np.unique(c)]
    out=[]
    for x in [z[:,0,0],z[:,0,1],z[:,1,0],z[:,1,1],z[:,2,0],z[:,2,1]]:
        _,a=np.unique(x,return_inverse=True)
        out.append(a)
    mat=[]
    for j in ids:
        weight=w*(c!=j)
        weight/=weight.sum()
        vals=[]
        for a in out:
            b=np.bincount(a,weights=weight)
            r=(np.cumsum(b)-.5*b)[a]
            r-=weight@r
            vals.append(r/np.sqrt(weight@(r*r)))
        gap=.5*(weight@((vals[3]-vals[5])*vals[0]+(vals[2]-vals[4])*vals[1]))
        mat.append(gap)
    return np.array(mat)


def benchmark(tag):
    t,v=load(tag)
    pref=preferences(t,'ice_area')
    out=[]; checks=[]; compare={}
    for name,ok in masks(pref).items():
        metric=contrast(t,v,ok,[tag,name],out)
        if not metric:
            continue
        if name in ['all','same','other','P13_other15','both_other','both_other15']:
            true={}
            for key in ['F','T']:
                true[key]=exact_rank(v[key][ok],t.cc.to_numpy()[ok],weights(t.focal.to_numpy()[ok]))
                np.testing.assert_allclose(true[key][0],metric[key]['rho_gap'][0],atol=1e-10)
            true['F-T']=true['F']-true['T']
            for key,a in true.items():
                checks.append([tag,name,key,*interval(a),*interval(metric[key]['rho_gap'])])
        if t.cc[ok].nunique()==19:
            compare[name]=metric
    tests=[]
    for high,low in [('same','other'),('P13_same15','P13_other15'),('both_same','both_other')]:
        if high in compare and low in compare:
            for key in v:
                for m in ['rho_gap','scaled','closer']:
                    tests.append([tag,high,low,key,m,*interval(compare[high][key][m]-compare[low][key][m])])
    return out,checks,tests


def negative(t,d,pos):
    vals=counts(d)
    out=[]
    for key in ['T','F']:
        a=vals[key]
        # Disjoint libraries for both sides of the comparison. Sex and batch shifts
        # can be biological or technical. They are not permutations of genotype.
        contrasts={
             'control_batch':(a[:,1]-a[:,0],a[:,3]-a[:,2]),
             'mutant_batch':(a[:,5]-a[:,4],a[:,7]-a[:,6]),
             'control_sex':(a[:,2]-a[:,0],a[:,3]-a[:,1]),
             'mutant_sex':(a[:,6]-a[:,4],a[:,7]-a[:,5]),
             'GxSex':((a[:,6]-a[:,2])-(a[:,4]-a[:,0]),(a[:,7]-a[:,3])-(a[:,5]-a[:,1])),
             'female':(a[:,4]-a[:,0],a[:,5]-a[:,1]),
             'male':(a[:,6]-a[:,2],a[:,7]-a[:,3]),
             'other_sexes':(a[:,4]-a[:,0],a[:,7]-a[:,3]),
             'other_sexes2':(a[:,6]-a[:,2],a[:,5]-a[:,1])}
        for kind,(x,y) in contrasts.items():
            z=np.column_stack([x,y])[pos]
            for nm,ok in masks(preferences(t,'ice_area'),False).items():
                if nm not in ['all','other','both_other','P13_other15']:
                    continue
                contrast(t,{key:z},ok,[kind,nm],out)
    return out


COLUMNS=['population','group','rows','genes','chromosomes','target','stat','value','lo','hi']


if __name__=='__main__':
    if sys.argv[1]=='negative':
        t,_=load('grid')
        d,pos=grid(t)
        out=pd.DataFrame(negative(t,d,pos),columns=COLUMNS)
        save(out,'technical.tsv')
        print(out.query("stat=='rho_gap'").pivot(index=['group','population'],columns='target',values='value').round(4))
    else:
        tag=sys.argv[1]
        a,b,c=benchmark(tag)
        q=pd.DataFrame(a,columns=COLUMNS)
        save(q,f'repeat_{tag}.tsv')
        save(pd.DataFrame(b,columns=['population','group','target','exact','exact_lo','exact_hi',
            'fixed','fixed_lo','fixed_hi']),f'ranks_{tag}.tsv')
        save(pd.DataFrame(c,columns=['population','high','low','target','stat','diff','lo','hi']),f'contrast_{tag}.tsv')
        print(q.query("stat in ('rho_gap','rep_gap') and target in ('F','T','F-T')").pivot(
            index=['group','genes'],columns=['stat','target'],values='value').round(4).to_string())
