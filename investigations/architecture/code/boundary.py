# investigations/architecture/code/boundary.py
"""Evaluate independent S6 structural boundary predictions without using lab peak labels."""
from omics import *

def table():
    m=pd.read_parquet(W/'s6.parquet',use_threads=False)
    d=m.iloc[:,:6].copy()
    d.columns=['chrom','start','end','mid','FDR','chi2']
    assert d.chrom.isin(AUTOS).all() and d.FDR.max()<.001
    assert ((d.start%25000==0)&(d.end==d.start+25000)&(d.mid==d.start+12500)).all()
    for k in ('S1','S2','S3','S4','S5'):
        prefix='cerebellar granule cell stage '+k+' '
        assert m[prefix+'total'].nunique()==1
        n=m.loc[0,prefix+'total']
        print(k,n)
        d[k]=m[prefix+'with boundary']/n
        np.testing.assert_allclose(d[k],m[prefix+'boundary probability'],atol=1.e-10)
    p=pd.read_parquet(WORK/'retained/contacts/pc1_bins.parquet',columns=['chrom','start','end','clean'],use_threads=False)
    d=d.merge(p[p.clean],on=['chrom','start','end'],validate='1:1')
    return d.sort_values(['chrom','start']).reset_index(drop=True)
def insulation(d,mode):
    out=[]
    for chrom,s in d.groupby('chrom'):
        scores=[]
        for age,t in zip(['P13','adult'],[0,6]):
            with np.load(WORK/'retained/contacts/band25'/f'{age}_{mode}_{chrom}.npz') as f:
                assert [age+'_'+k for k in f['samples']]==LIB[t:t+6]
                scores.append(f['observed_expected'])
        y=np.concatenate(scores,axis=2)
        i=s.start.to_numpy()//25000
        q={}
        # Crossing pixels from the k bins upstream to k bins downstream,
        # skipping the central candidate. Keep pixels measured in all libraries.
        for k in [4,8,16]:
            tally=np.zeros((len(i),12))
            n=np.zeros(len(i),int)
            for left in range(1,k+1):
                for right in range(1,k+1):
                    a=y[i-left,left+right-1]
                    use=np.isfinite(a).all(axis=1)
                    tally[use]+=a[use]
                    n+=use
            good=n>=.8*k*k
            assert (tally[good]>0).all()
            value=np.full((len(i),12),np.nan)
            value[good]=-np.log2(tally[good]/n[good,None])
            for label,x in zip(LIB,value.T):
                q['w'+str(k)+'_'+label]=x
            q['n'+str(k)]=n
        out.append(pd.DataFrame(q,index=s.index))
    return pd.concat(out).loc[d.index]
def run():
    d=table()
    rows=[];samples=[]
    for mode in ['ice','raw']:
        scores=insulation(d,mode)
        write(pd.concat([d,scores],axis=1),'boundary_'+mode+'.tsv.gz')
        for k in [4,8,16]:
            mat=scores[['w'+str(k)+'_'+lib for lib in LIB]].to_numpy()
            ok=np.isfinite(mat).all(axis=1)
            g=d[ok]
            val=mat[ok]
            print(mode,k,len(g))
            for group,early,late in [('mature','S2','S4'),('life','S1','S5')]:
                x=z((g[late]-g[early]).to_numpy())
                level=z((g[late]+g[early]).to_numpy())
                for cov,z0 in [('none',None),('base',np.column_stack([level,level**2,pd.get_dummies(g.chrom,dtype=float,drop_first=True)]))]:
                    stat,w=projections(x,val,g.chrom.to_numpy(),z0,boot=True)
                    ids=dict(scheme=mode,k=k,axis=group,cov=cov)
                    rows.append(stat.assign(**ids))
                    samples.append(ids|dict(zip(LIB,w)))
    res=pd.concat(rows)
    print(res.query("scheme=='ice' and axis=='mature' and cov=='none'")[['k','contrast','estimate','lo','hi','pearson','chr_lo','chr_hi']].round(5).to_string(index=False))
    write(res,'boundary_effects.tsv')
    write(pd.DataFrame(samples),'boundary_projections.tsv')
if __name__=='__main__':run()
