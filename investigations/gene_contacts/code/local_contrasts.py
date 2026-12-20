# investigations/gene_contacts/code/local_contrasts.py
"""Within-gene response magnitudes using external normal acetylation to define the bands."""
from inputs import read,save,TARGET
from similarity import counts
from strength import interval
from scipy.stats import t as student
import numpy as np
import pandas as pd

KEYS=['ac10','ac14','ac20','RNA','c_adult_ac']
LAB=['d_adult_ub','d_adult_ac','d_adult_atac','RNA_diff','ac20','ac10','ac14','log_tss','log_n']
CHEM=['T','H','F','M']


def load():
    s=read(TARGET/'scale_input.parquet')
    q=read(TARGET/'grid.parquet').set_index(['chrom','start'])
    d=q.loc[pd.MultiIndex.from_frame(s[['chrom','start']])].reset_index()
    assert d.gene.equals(s.gene)
    v=counts(d)
    for k,z in v.items():
        dif=z[:,4:]-z[:,:4]
        for j in range(2):
            np.testing.assert_allclose(dif[:,j::2].mean(1),s[k+str(j+1)],atol=1e-10)
    prev={}
    for k in 'MHT':
        prev[k]=d[[k+str(i) for i in range(8)]].to_numpy()
    return s,v,prev


def candidates(s,label):
    g=s.groupby('gene')
    n=g.gene.transform('size')
    use=n.ge(6)
    fifth=n//5
    up=g[label].rank(ascending=False,method='first')<=fifth
    dn=g[label].rank(ascending=True,method='first')<=fifth
    ok=use&~(up&dn)
    high=s.loc[ok&up].copy()
    low=s.loc[ok&dn].copy()
    # A tie at both ends (e.g. uniformly undetected RNA) does not define an orientation.
    valid=high.groupby('gene')[label].min()>low.groupby('gene')[label].max()
    ids=valid[valid].index
    a=high.loc[high.gene.isin(ids),['gene']].reset_index(names='i')
    b=low.loc[low.gene.isin(ids),['gene']].reset_index(names='j')
    p=a.merge(b,on='gene',validate='many_to_many')
    assert (s.loc[p.i,label].to_numpy()>s.loc[p.j,label].to_numpy()).all()
    return p


def freeze(s,both,young,batch):
    # Match one pair per gene among the tail bins. Use neither measured outcome
    # nor control of the evaluation batch to select this closest pair.
    v={k:both[k][:,batch::2][:,:2].mean(1) for k in ['T','H']}
    for k in ['T','H']:
        assert np.array_equal(v[k],both[k][:,[batch,batch+2]].mean(1))
        v['young_'+k]=young[k][:,[batch,batch+2]].mean(1)
    return np.column_stack([v[k] for k in ('T','H','young_T','young_H')])


def closest(cand,baseline,tight):
    gap=abs(baseline[cand.i]-baseline[cand.j])
    limit=np.array([5.,3.,5.,3.])*(.5 if tight else 1.)
    valid=np.all(gap<=limit,axis=1)
    scores=np.sum((gap/limit)**2,axis=1)
    d=cand.loc[valid].copy()
    d['score']=scores[valid]
    best=d.sort_values(['score','i','j']).drop_duplicates('gene')
    assert best.gene.is_unique
    return best


def gene_values(s,high,age,test,p,tag):
    measured={}
    for k in CHEM:
        ctrl=high[k][:,test]
        mut=high[k][:,test+4]
        measured[k]=mut-ctrl
        measured['ctrl_'+k]=ctrl
    for k in 'TH':
        measured['P12ctrl_'+k]=age[k][:,test]
        measured['P12_'+k]=age[k][:,test+4]-age[k][:,test]
        measured['interaction_'+k]=measured[k]-measured['P12_'+k]
    measured.update({k:s[k].to_numpy()[:,None] for k in LAB})
    d=s.iloc[p.i].copy()
    genes,ref,n=np.unique(d.gene,return_inverse=True,return_counts=True)
    chrom=s.drop_duplicates('gene').set_index('gene').loc[genes,'cc'].to_numpy()
    assert np.unique(chrom).size==19
    cols=[]
    for i,k in enumerate(measured):
        for side,idcol in [('high','i'),('low','j')]:
            a=measured[k][p[idcol]]
            v=np.column_stack([np.bincount(ref,weights=t)/n for t in a.T])
            if side=='high':
                pos=v
            else:
                neg=v
        for side,m in [('high',pos),('low',neg),('difference',pos-neg)]:
            mean=m.mean(axis=1)
            assert np.isfinite(mean).all()
            totals=np.bincount(chrom,weights=mean)[1:]
            count=np.bincount(chrom)[1:]
            st=interval(np.r_[mean.mean(),(mean.sum()-totals)/(len(mean)-count)])
            pools=m.mean(axis=0)
            record=dict(tag,feature=k,side=side,genes=len(mean),estimate=st[0],lo=st[1],hi=st[2],
                        positive=int((mean>0).sum()),negative=int((mean<0).sum()),above1=int((mean>1).sum()),
                        below1=int((mean< -1).sum()))
            if m.shape[1]>1:
                for h,r in zip(test,pools,strict=True):
                    record[['F1','F2','M1','M2'][h]]=r
            cols.append(record)
    return cols


def run():
    s,d,p=load()
    results=[]; roster=[]
    for scope,z in [('all',s),('interior',s[s.log_tss>=np.log(20000)]),
                    ('coverage',s[(s.RNA_c>=50)&(s.log_n>=np.log(25))])]:
        for feature in KEYS:
            if scope!='all' and feature not in ['ac20','RNA']:
                continue
            pairs=candidates(z,feature)
            assert np.array_equal(s.loc[pairs.i,'gene'],s.loc[pairs.j,'gene'])
            for label in ['unrestricted','close','tight']:
                if label!='unrestricted' and (scope!='all' or feature not in ['ac10','ac20','RNA']):
                    continue
                for batch in ([-1] if label=='unrestricted' else [0,1]):
                    chosen=pairs if batch==-1 else closest(pairs,freeze(s,d,p,batch),label=='tight')
                    test=np.arange(4) if batch==-1 else np.array([1-batch,3-batch])
                    if batch!=-1:
                        assert not np.any(test%2==batch)
                    key=dict(scope=scope,selection=feature,match=label,screen=batch+1)
                    results.extend(gene_values(s,d,p,test,chosen,key))
                    roster.append(chosen.assign(**key)[['gene','i','j',*key]])
    v=pd.concat(roster,ignore_index=True)
    v['hi_start']=s.start.to_numpy()[v.i]
    v['lo_start']=s.start.to_numpy()[v.j]
    v['chrom']=s.chrom.to_numpy()[v.i]
    save(v,'selection_pairs.parquet')
    out=pd.DataFrame(results)
    save(out,'local_effects.tsv')
    print(out.query("side=='difference'").pivot(index=['scope','selection','match','screen','genes'],
            columns='feature',values='estimate')[['T','H','F','M','ctrl_T','ctrl_H','P12ctrl_T','P12_T','d_adult_ub','d_adult_ac','RNA_diff']].round(3).to_string())
    print(out.query("selection=='ac20' and scope=='all' and feature in ['T','F'] and side=='difference'").round(3).to_string(index=False))


if __name__=='__main__':
    run()
