# reviews/synthesis_maturation/code/interaction.py
"""Direct age difference, separate pooled contrasts and independent assessment of the held-out bands."""
from compare import *
def run():
    t=read(OUT/'cg_sums.tsv.gz')
    subset=t[(t.panel=='raw_U')&t.support.isin(['lab','c1_depth5','c7_depth5'])]
    pooled=[]
    medians=[]
    for support,d in subset.groupby('support'):
        v=[]
        for a,u in d.groupby('assignment'):
            panel=[]
            for arm in ['KR','Ac']:
                vals=[]
                for band in BANDS:
                    y=u[u.arm.eq(arm)&u.band.eq(band)].sort_values('chrom')
                    assert np.array_equal(y.chrom,np.arange(1,20))
                    totals=BOOT@y[['weight']+LAB].to_numpy()
                    means=totals[:,1:]/totals[:,:1]
                    vals.append(means[:,[1,3]]-means[:,[0,2]])
                values=np.stack(vals,axis=1)
                panel.append(np.concatenate([values,values[:,0:1,:]-values[:,[2,1],:]],axis=1))
            f=np.stack([panel[0],panel[1],panel[1]-panel[0]],axis=1)
            v.append(f)
            for j,arm in enumerate(['KR','Ac','difference']):
                for k,band in enumerate(['core','mid','outer','core_outer','core_mid']):
                    for pos,label,col in [(0,'P12',1),(1,'adult',2)]:
                        pooled.append(dict(support=support,arm=arm,band=band,assignment=a,age=label,
                                           pool=a[3]+str(3-int(a[col])),estimate=f[0,j,k,pos]))
        z=np.mean(v,axis=0)
        for j,arm in enumerate(['KR','Ac','difference']):
            for k,band in enumerate(['core','mid','outer','core_outer','core_mid']):
                for name,values in [('P12',z[:,j,k,0]),('adult',z[:,j,k,1]),('interaction',z[:,j,k,1]-z[:,j,k,0])]:
                    medians.append(dict(support=support,arm=arm,band=band,metric=name,**summary(values)))
    q=write(pooled,'age_assignments.tsv')
    g=q.groupby(['support','arm','band','age','pool']).estimate.agg(['mean','size']).reset_index()
    assert (g['size']==2).all()
    write(g,'age_pools.tsv')
    results=write(medians,'interaction.tsv')
    print(results.query("support=='c1_depth5' and metric=='interaction'").round(3).to_string(index=False))
    print(g.query("support=='c1_depth5' and arm=='difference' and band=='core_outer'").round(3).to_string(index=False))
if __name__=='__main__':run()
