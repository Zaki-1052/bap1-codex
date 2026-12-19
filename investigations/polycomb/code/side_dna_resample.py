# investigations/polycomb/code/side_dna_resample.py
"""Genomic uncertainty for paired H3K36me2 side effects at common CGs and the independent-batch test."""
from side_evidence import *
from side_dna import from_sites
import argparse

def investigate(weights,r,x,d,minimum):
    use=x['ncg'].min(axis=1)>=minimum
    ix,w,meta=paired_weights(d.landmark,weights,use)
    if meta['n']<40:raise RuntimeError((r,meta))
    fn=chromosome_draws(d.chrom.to_numpy()[ix])
    den=fn(w.sum(axis=1,keepdims=True))
    info=qc_samples()
    a=x['signal'][ix]*100
    assert np.isfinite(a).all()
    rows=[]
    for mark,y in [('mc',a[:,:,:,0]),('hmc',a[:,:,:,1]),('sum',a.sum(axis=3))]:
        upper,lower=oriented(w,y)
        diff=upper-lower
        signals=diff.sum(axis=0)
        samples=fn(diff)/den
        outcome={};uncertainty={}
        for name,choose in [('P12',info.stage.eq('P12')),('adult',info.stage.eq('adult')),
                 ('adult_B1',info.stage.eq('adult')&info.batch.eq(1)),('adult_B2',info.stage.eq('adult')&info.batch.eq(2))]:
            indices=np.flatnonzero(choose)
            q=signals[indices]
            u=samples[:,indices]
            outcome[name]=np.diff(q.reshape(2,-1),axis=0)[0]
            uncertainty[name]=np.diff(u.reshape(len(u),2,-1),axis=1)[:,0].mean(axis=1)
            assert list(info.loc[choose,'condition'])==['control']*(len(q)//2)+['mutant']*(len(q)//2)
            rows.append(dict(base=mark,cohort=name,**meta,**effect(q,u)))
        for late,early in [('adult','P12'),('adult_B2','adult_B1')]:
            a0=outcome[early];b0=outcome[late]
            y=(uncertainty[late]-uncertainty[early])
            lo,hi=welch4([a0,b0],[-1,1])
            c0,c1=np.quantile(y,[.025,.975])
            rows.append(dict(base=mark,cohort=late+'_minus_'+early,**meta,
                       estimate=b0.mean()-a0.mean(),low=lo,high=hi,chr_low=c0,chr_high=c1))
    return rows

def run(extra):
    d=read(TAB/'side_measures.tsv.gz')
    data=read(TAB/'side_dna_values.tsv.gz')
    y=from_sites(data,d)
    all_weights=fixed_weights(extra)
    out=[]
    for (scope,r),w in all_weights.items():
        for q in [1,10,30] if scope=='complete' else [10]:
            for where in ['inner','near','outer'] if scope=='complete' and q==10 else [r]:
                key=dict(group=scope,assign=r,where=where,min_cg=q)
                rows=investigate(w,r,y[where],d,q)
                out.extend([{**key,**row} for row in rows])
    v=pd.DataFrame(out)
    # Original direct calculation is a separate estimator implementation.
    original=read(TAB/'side_dna_effects.tsv.gz')
    original=original[(original.frac==.25)&original.match.eq('local')].rename(columns={'scope':'cohort'})
    w=v[v.group.eq('complete')&v.cohort.ne('adult_B2_minus_adult_B1')]
    cmp=w.merge(original,on=['group','assign','where','min_cg','base','cohort'],validate='1:1')
    assert len(cmp)==len(w)
    for k in ('estimate','low','high','support'):
        np.testing.assert_allclose(cmp[k+'_x'],cmp[k+'_y'],atol=1e-6)
    print('Verified',len(cmp),'estimates against initial calculation')
    name='adjusted' if extra else 'main'
    write(v,TAB/f'side_dna_resampled_{name}.tsv.gz')
    print(v.query("assign==where and cohort=='adult' and min_cg==10").pivot(index=['group','assign'],columns='base',values='estimate').round(3).to_string())
    print(v.query("group=='complete' and assign==where and cohort=='adult' and min_cg==10")[[
          'assign','base','n','support','estimate','low','high','chr_low','chr_high']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--extra',action='store_true')
    run(p.parse_args().extra)
