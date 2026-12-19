# investigations/polycomb/code/methyl_age.py
"""Compare age effects in nuclear RNA for the fixed four-arm gene assignment."""
import numpy as np
import pandas as pd
from scipy.stats import t

from gene_timing import RGENE,designs,linear
from helpers import TAB,read,write
from methyl_readouts import CONTRAST,ARM
from side_evidence import chromosome_draws
from window_rna import LIBS
from window_rna_test import HELD


def load():
    q=read(TAB/'methyl_keys_genes.tsv')
    a=read(TAB/'timing_genes.tsv.gz').set_index('landmark').loc[q.landmark].reset_index()
    assert len(q)==760 and q.ensembl.is_unique and q.id10.is_unique
    assert q.ensembl.equals(a.ensembl) and q.id10.equals(a.id10)
    s=read(RGENE/'public_rnaseq_biology.tsv')
    values=read(RGENE/'salmon_joint_unadjusted_normalized_counts.tsv').set_index('gene_id')
    assert len(s)==24 and set(s.accession)==set(values.columns)
    raw=values.loc[q.id10,s.accession].to_numpy(dtype='f8')
    assert np.isfinite(raw).all() and raw.min()>=0
    base=np.log2(raw+.5)
    annotations=a[['log2_early_genotype','log2_adult_genotype','log2_genotype_age_interaction']].to_numpy(dtype='f8')
    np.testing.assert_allclose(annotations[:,1]-annotations[:,0],annotations[:,2],atol=1.e-6)
    return q,s,base,annotations


def age_fit(s,y):
    # Estimate each conditional contrast using its own residual variance. This
    # also checks the coefficients of the joint, pooled-variance model.
    arms=[]
    for age in ['p12','adult']:
        flag=s.stage.eq(age).to_numpy()
        m=s[flag]
        assignment=m.condition.eq('mut').astype(float).to_numpy()
        keys=m[['age_days','sex','birth_date','collection_date']].astype(str).agg('-'.join,axis=1)
        x=np.column_stack([pd.get_dummies(keys,dtype=float).to_numpy(),assignment])
        assert np.linalg.matrix_rank(x)==x.shape[1]
        v=y[flag]
        inv=np.linalg.inv(x.T@x)
        beta=inv@(x.T@v)
        res=v-x@beta
        df=len(v)-len(beta)
        assert df>=2
        variance=inv[-1,-1]*(res@res)/df
        arms.append((beta[-1],variance,df))
    a,b=arms
    var=a[1]+b[1]
    df=var**2/(a[1]**2/a[2]+b[1]**2/b[2])
    arms.append((b[0]-a[0],var,df))
    return arms


def run():
    q,s,base,annotated=load()
    held=set(LIBS[k] for k in HELD)
    use=s.stage.eq('p12')|s.public_name.isin(held)
    assert use.sum()==18 and s.stage.eq('p12').sum()==10
    weights=q[ARM].to_numpy()
    np.testing.assert_allclose(weights.sum(axis=0),1.)
    fn=chromosome_draws(q.chrom.to_numpy())
    mass=fn(weights)
    all_gene=read(TAB/'methyl_disjoint_genes_effects.tsv')
    previous=all_gene[all_gene.outcome.eq('gene_RNA')].set_index('contrast')
    records=[];samples=[]
    for choice,rows in [('held_adult',use),('all',s.stage.notna())]:
        data=base[:,rows.to_numpy()]
        m=s[rows].reset_index(drop=True)
        z=designs(m)
        fit=np.linalg.pinv(z)@data.T
        effects=np.column_stack([fit[-2],fit[-2]+fit[-1],fit[-1]])
        chromosome=np.stack([fn(w[:,None]*effects)/mass[:,j,None] for j,w in enumerate(weights.T)],axis=1)
        prior=np.stack([fn(w[:,None]*annotated)/mass[:,j,None] for j,w in enumerate(weights.T)],axis=1)
        for tag,coefficient in CONTRAST.items():
            coefficient=np.asarray(coefficient)
            h=weights@coefficient
            contrast=h@data
            # The same genes and weights are used for both ages.
            values=linear(contrast,m)
            independent=age_fit(m,contrast)
            boot=np.einsum('j,xjk->xk',coefficient,chromosome)
            b0=np.einsum('j,xjk->xk',coefficient,prior)
            if choice=='held_adult':
                np.testing.assert_allclose(values[1]['estimate'],previous.at[tag,'estimate'],atol=1.e-8)
            for j,term in enumerate(values):
                e,v,df=independent[j]
                np.testing.assert_allclose([e,term['estimate']],h@effects[:,j],atol=1.e-8)
                width=t.ppf(.975,df)*np.sqrt(v)
                lo,hi=np.quantile(boot[:,j],[.025,.975])
                a,b=np.quantile(b0[:,j],[.025,.975])
                records.append(dict(subset=choice,contrast=tag,**term,individual_low=e-width,individual_high=e+width,
                                individual_df=df,chr_low=lo,chr_high=hi,full_adjusted=h@annotated[:,j],
                                full_adjusted_low=a,full_adjusted_high=b))
            samples.append(m[['public_name','stage','age_days','condition','sex','birth_date','collection_date']].assign(
                    comparison=choice,contrast=tag,observed=contrast))
    r=pd.DataFrame(records)
    write(r,TAB/'methyl_gene_age.tsv')
    write(pd.concat(samples,ignore_index=True),TAB/'methyl_gene_age_libraries.tsv.gz')
    print(r.query("subset=='held_adult'")[['contrast','age','estimate','low','high','individual_low','individual_high',
             'chr_low','chr_high','full_adjusted']].round(4).to_string(index=False))


if __name__=='__main__':
    run()

