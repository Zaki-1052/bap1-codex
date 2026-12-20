# investigations/discordance/code/paired_chemistry.py
"""Disjoint subsets, complete paired means, magnitudes, counts and uncertainty."""
from composition import *
from scipy.stats import t as student

def contrast(y,c):
    assert np.isfinite(y).all()
    avg=np.mean(y)
    v=np.array([np.mean(y[c!=a]) for a in AUTO])
    half=student.ppf(.975,18)*np.sqrt(18)*np.std(v)
    return avg,avg-half,avg+half

def summarize():
    g=pd.read_parquet(TAB/'genes_chemistry.parquet').set_index('row_id')
    x=pd.read_parquet(TAB/'paired_genes.parquet')
    out=[]
    counts=[]
    for (tag,fold),d in x.groupby(['test','fold']):
        a,b=[d[d.arm.eq(l)].set_index('gene').sort_index() for l in ['inside','rest']]
        assert a.index.equals(b.index)
        first=a.index
        for which,mask in [('all',a['T'].notna()),('defined',a.F.notna()&b.F.notna()),
                           ('long',g.loc[first,'width'].ge(50000)),('opposite_calls',g.loc[first,'oppose'])]:
            u,v=a.loc[mask.values],b.loc[mask.values]
            if len(u)<100:continue
            c=u.chrom.to_numpy()
            fields=['T','M','H','control_T','control_H','S']
            if which=='defined':
                fields+=['F','amount','composition','control_F']
                for q in (u,v):np.testing.assert_allclose(q.M,q.amount+q.composition,atol=1e-8)
            info=dict(test=tag,fold=fold,subset=which,n=len(u))
            for key in fields:
                for arm,mat in [('in',u),('out',v),('gap',u)]:
                    unit=mat[key].to_numpy()
                    if arm=='gap':unit=unit-v[key].to_numpy()
                    mu,lo,hi=contrast(unit,c)
                    stat=dict(**info,arm=arm,outcome=key,mean=mu,median=np.median(unit),genome_lo=lo,genome_hi=hi,
                              positive=(unit>0).sum(),negative=(unit<0).sum(),higher1=(unit>1).sum(),lower1=(unit< -1).sum())
                    if key+'0' in mat and fold=='all':
                        keys=[key+str(i) for i in range(4)]
                        q=mat[keys].to_numpy()
                        if arm=='gap':q=q-v[keys].to_numpy()
                        values=q.mean(axis=0)
                        assert abs(mu-values.mean())<1.e-6
                        half=student.ppf(.975,3)*np.std(values,ddof=1)/2
                        stat.update(dict(zip(['F1','F2','M1','M2'],values)),pool_lo=mu-half,pool_hi=mu+half)
                    out.append(stat)
            counts.append(dict(**info,
                         H_up_inside_down_out=((u.H>0)&(v.H<0)).sum(),H_down_inside_up_out=((u.H<0)&(v.H>0)).sum(),
                         both_gain_inside_opposite_out=((u.H>0)&(u.M>0)&(v.H<0)&(v.M>0)).sum(),
                         converse=((u.H<0)&(u.M>0)&(v.H>0)&(v.M>0)).sum(),
                         T_positiveH_positive=((u['T']>v['T'])&(u.H>v.H)).sum(),
                         T_negativeH_negative=((u['T']<v['T'])&(u.H<v.H)).sum()))
    z=pd.DataFrame(out)
    cc=pd.DataFrame(counts)
    write(z,TAB/'same_gene_effects.tsv')
    write(cc,TAB/'same_gene_counts.tsv')
    print(cc.query("subset=='all'").to_string(index=False))
    print(z.query("subset=='defined'").pivot(index=['test','fold','n','arm'],columns='outcome',values='mean').round(3).to_string())
if __name__=='__main__':summarize()
