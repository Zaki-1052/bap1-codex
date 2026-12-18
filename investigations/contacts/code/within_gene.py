# investigations/contacts/code/within_gene.py
"""Evaluate associations across positions inside the same protein-coding gene."""
from common import *
from rna_adjust import inputs,PC,UK,K3,STRUCT
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression

def demean(values,idx,n):
    means=np.stack([np.bincount(idx,weights=v)/n for v in values.T],axis=1)
    return values-means[idx]

def assess(d,label):
    d=d.copy()
    occupancy=d.single.value_counts()
    d=d.loc[d.single.isin(occupancy.index[occupancy>=3])].copy()
    chrom=d.chrom.str[3:].astype(int).to_numpy()-1
    genes,ix,n=np.unique(d.single,return_inverse=True,return_counts=True)
    assert np.all(n>=3)
    assert d.groupby('single').chrom.nunique().max()==1
    d['position2']=d.position**2
    d['position3']=d.position**3
    d['left']=d.position.lt(.2).astype(int); d['right']=d.position.gt(.8).astype(int)
    simple=['position','position2','position3','left','right']
    local=simple+[c for c in d if c.startswith(('cov_','near_100_','near_500_')) and c!='cov_count']
    conditions={'within':[],'position':simple,'local_RNA':local,
                'RNA_chromatin':local+[c for c in STRUCT if c!=UK]}
    outcomes=[f'bin_{k}' for k in ['total','fraction','mc','hmc']]
    predictors=[PC,UK]
    y=d[predictors+outcomes].to_numpy()
    y=demean(y,ix,n)
    weight=1./n[ix]
    print(label,'distinct genes',len(genes),'bins',len(d),'genes>=5 bins',np.sum(n>=5))
    rng=np.random.default_rng(5270)
    bootstrap=rng.multinomial(19,np.ones(19)/19,size=5000)
    rows=[]; gene_results=[]
    for model,features in conditions.items():
        if features:
            x=demean(d[features].to_numpy(dtype=float),ix,n)
            residual=np.zeros_like(y)
            for c in np.unique(chrom):
                keep=chrom!=c
                result=LinearRegression(fit_intercept=False).fit(x[keep],y[keep],sample_weight=weight[keep])
                residual[~keep]=y[~keep]-result.predict(x[~keep])
        else: residual=y
        for j,measure in enumerate(predictors):
            a=residual[:,j]
            for k,t in enumerate(outcomes):
                b=residual[:,k+len(predictors)]
                def moments(vals):
                    return np.bincount(chrom,weights=vals*weight,minlength=19)
                xy=moments(a*b);xx=moments(a*a);yy=moments(b*b)
                corr=xy.sum()/np.sqrt(xx.sum()*yy.sum())
                intervals=np.quantile((bootstrap@xy)/np.sqrt((bootstrap@xx)*(bootstrap@yy)),[.025,.975])
                beta=xy.sum()/xx.sum()
                gcov=np.bincount(ix,weights=a*b)/n
                relevant=(n>=5)&(gcov!=0)
                rows.append([label,model,measure,t,len(d),len(genes),corr,beta,*intervals,(xy>0).sum(),
                          int(((gcov>0)&relevant).sum()),int(relevant.sum())])
                if model=='RNA_chromatin' and ((j==0 and k==1) or (j==1 and k==0)):
                    gene_results.extend([[label,measure,t,g,ng,nc] for g,ng,nc in zip(genes,n,gcov,strict=True)])
    return rows,gene_results

def main():
    info()
    source=inputs()
    raw=source.loc[source.single.notna()].copy()
    rows=[]; genes=[]
    for label,coverage in [('all',raw),('outside_ATAC',raw[raw.full_n>=10]),
                          ('high_RNA',raw[raw.cov_count>=500]),('middle',raw[raw.position.between(.15,.85)])]:
        d=coverage.copy()
        for mark in ['total','fraction','mc','hmc']:
            d['bin_'+mark]=d[('full_'+mark) if label=='outside_ATAC' else ('adult_'+mark+'_response')]
        d=d.dropna(subset=['bin_fraction'])
        stats,details=assess(d,label); rows.extend(stats);genes.extend(details)
    tab=pd.DataFrame(rows,columns=['cohort','control','predictor','outcome','bins','genes','r','slope','chrom_low',
                                   'chrom_high','chrom_positive','positive_gene_covariance','nonzero_genes_5bins'])
    print(tab[(tab.cohort=='all')&tab.outcome.isin(['bin_total','bin_fraction'])].round(4).to_string(index=False))
    tsv(tab,'within_gene.tsv')
    tsv(pd.DataFrame(genes,columns=['cohort','predictor','outcome','gene','n','covariance']),'within_gene_values.tsv.gz')
if __name__=='__main__': main()
