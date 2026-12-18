# investigations/noncg/code/deep_validation.py
"""Sample-level and technical checks of the adult EM contrasts."""
import os,itertools
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.stats as st
from pilot_quantify import OUT,read_core,row_sum,rate,method_delta,TRACKS
from pilot_extract import ROOT,sha256
from deep import SAMPLES,contrast

def ols(y,x):
    assert np.linalg.matrix_rank(x)==x.shape[1] and len(y)>x.shape[1]
    d=len(y)-x.shape[1]
    b=np.linalg.lstsq(x,y,rcond=None)[0]
    sigma2=((y-x@b)**2).sum(axis=0)/d
    se=np.sqrt(sigma2*np.linalg.inv(x.T@x)[1,1])
    width=se*st.t.ppf(.975,d)
    return b[1],se,b[1]-width,b[1]+width,d

def sex_qc():
    deep=pd.read_csv(OUT/'deep_meta.tsv',sep='\t')
    pilot=pd.read_csv(OUT/'pilot_qc.tsv',sep='\t')
    p=ROOT/'mariner_hi-c/biomodal/upstream/metadata.csv'
    pools=pd.read_csv(p,index_col=0).T
    print('evoC metadata',p,sha256(p))
    rel=pd.concat([deep[['sample_id','genotype','sex','mapped_X','mapped_Y','total_mapped']].assign(cohort='deep'),
                   pilot[['sample_id','genotype','mapped_X','mapped_Y','total_mapped']].assign(cohort='pilot')],ignore_index=True)
    rel['Y_over_X']=rel.mapped_Y/rel.mapped_X
    rel['X_per_1000']=1000*rel.mapped_X/rel.total_mapped
    rel['Y_per_1000']=1000*rel.mapped_Y/rel.total_mapped
    rel['confirmed_evoC_overlap']=None
    for i,r in rel[rel.cohort=='pilot'].iterrows():
        k=r.sample_id.split('_')[1]
        ids=[i for i,x in pools.mice_pooled.dropna().items() if k in x.split('-')]
        if ids: rel.at[i,'confirmed_evoC_overlap']=','.join(ids)
    return rel

def global_means(g,y,meta):
    gen=(meta.genotype=='mut').to_numpy(dtype=int)
    sex=(meta.sex=='M').to_numpy(dtype=int)
    suffix=(meta.suffix==2).to_numpy(dtype=int)
    common=np.c_[np.ones(8),gen,sex]
    rows=[]
    for key,data in y.items():
        fp=100*(meta['lambda_'+key.lower()+'_rate'].to_numpy() if key!='excess' else (meta.lambda_ca_rate-meta.lambda_cy_rate).to_numpy())
        for label,keep in [('all',np.ones(len(g),bool)),('long',g.width>=50000),('long_clean',(g.width>=50000)&(~g.black)&(g.n_same==0))]:
            means=data[keep].mean(0)
            for setup,target,X in [('raw',means,common),('subtract_lambda',means-fp,common),
                                   ('adjust_lambda',means,np.c_[common,fp]),('adjust_lambda_suffix',means,np.c_[common,fp,suffix]),
                                   ('adjust_puc19_CH',means,np.c_[common,meta.puc19_ch_rate.to_numpy()*100])]:
                b,se,lo,hi,d=ols(target,X)
                rows.append(dict(context=key,subset=label,n_gene=sum(keep),model=setup,n_library=8,df=d,
                                 beta_pp=b,se=se,ci95low=lo,ci95high=hi,
                                 ctrl_mean_pp=target[:4].mean(),mut_mean_pp=target[4:].mean()))
    return pd.DataFrame(rows)

def pilot(g,y,meta):
    # Select gene sets independently in the deep libraries. Pilot comparisons use separate assay outputs.
    n,m=read_core(g.row)
    rows=[]
    split=[('all',np.arange(8)),('M',np.array([0,1,4,5])),('F',np.array([2,3,6,7])),
           ('suffix1',np.array([0,2,4,6])),('suffix2',np.array([1,3,5,7])),('omit_deep',np.array([0,1,2,3,4,7]))]
    split+=[('omit_'+s,np.delete(np.arange(8),i)) for i,s in enumerate(SAMPLES)]
    pop=[('long_clean',(g.width>=50000)&~g.black&(g.n_same==0)),('long',g.width>=50000),('all',g.analysis)]
    for name,mask in pop:
        use=mask.to_numpy()
        for select,j in split:
            x=y['CA'][:,j]
            groups=(meta.genotype.to_numpy()[j]=='mut')
            value=x[:,groups].mean(1)-x[:,~groups].mean(1)
            pct=st.rankdata(value[use])/use.sum()
            extreme1=np.flatnonzero(use)[pct<=.10]
            extreme2=np.flatnonzero(use)[pct>.90]
            # Split comparisons in both deep and pilot libraries are descriptive, with no read-level p-values.
            row0=dict(subset=name,selector=select,selector_libraries=','.join(meta.index[j]),n_select=use.sum(),
                      rho_with_complete=st.spearmanr(value[use],g.loc[use,'CA_d_raw']).statistic,
                      n_high=len(extreme2),n_low=len(extreme1),mean_high=value[extreme2].mean(),mean_low=value[extreme1].mean())
            for ctx in ['CA','CAC','CAother','CTC','CC']:
                tn=row_sum(n,ctx);tm=row_sum(m,ctx)
                d=method_delta(rate(tn,tm))
                low=rate(tn[extreme1].sum(0),tm[extreme1].sum(0))
                high=rate(tn[extreme2].sum(0),tm[extreme2].sum(0))
                for col,method in enumerate(['emseq','wgbs']):
                    ok=use&np.isfinite(d[:,col])
                    a=slice(col*4,col*4+4)
                    c=(high-low)[a]
                    beta=np.polyfit(value[ok],d[ok,col],1)[0]
                    rows.append(dict(**row0,context=ctx,method=method,n_common=ok.sum(),
                                     rho=st.spearmanr(value[ok],d[ok,col]).statistic,
                                     slope=beta,
                                     high_d_pp=method_delta(high)[col],low_d_pp=method_delta(low)[col],
                                     high_vs_low_pp=c[2:].mean()-c[:2].mean(),min_pair_difference=c[2:].min()-c[:2].max(),
                                     **{f'high_minus_low_{key.split("_")[2]}':v for key,v in zip(list(TRACKS)[a],c)}))
    return pd.DataFrame(rows)

def run():
    rel=sex_qc()
    rel.to_csv(OUT/'sex_and_overlap.tsv',sep='\t',index=False,na_rep='NA')
    print(rel.to_string(index=False))
    g=pd.read_csv(OUT/'pilot_genes.tsv.gz',sep='\t')
    g=g.loc[g.analysis].reset_index(drop=True)
    assert len(g)==19600 and g.gene_id.is_unique and g.row.is_unique
    meta=pd.read_csv(OUT/'deep_meta.tsv',sep='\t').set_index('sample_id').loc[SAMPLES]
    c=pd.read_csv(OUT/'deep_counts.tsv.gz',sep='\t')
    def matrix(k):return c.pivot(index='gene_id',columns='sample_id',values=k).loc[g.gene_id,SAMPLES].to_numpy()
    y={k:rate(matrix(k+'_total_coverage'),matrix(k+'_meth_reads')) for k in ['CA','CH','CY']}
    y['excess']=y['CA']-y['CY']
    for k,m in y.items():
        assert np.isfinite(m).all()
        if k in ['CA','CY','excess']:
            np.testing.assert_allclose(contrast(m),g[k+'_d_raw'],atol=1e-8)
    a=global_means(g,y,meta)
    a.to_csv(OUT/'global_means.tsv',sep='\t',index=False)
    print(a.loc[a.subset=='all'].to_string(index=False))
    b=pilot(g,y,meta)
    b.to_csv(OUT/'pilot_splits.tsv',sep='\t',index=False)
    print(b.loc[(b.subset=='long_clean')&b.selector.isin(['all','M','F','omit_deep'])].to_string(index=False))

if __name__=='__main__':run()
