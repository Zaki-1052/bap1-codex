# investigations/contacts/code/intervals.py
"""Chromosome uncertainty for descriptive contrasts in linked genes, bins and contacts."""
from common import *
from scipy.stats import spearmanr
from k36_context import K0,UK
from scipy.stats import rankdata

def boot_matrix(d,rep=5000):
    c=d.chrom.str[3:].astype(int).to_numpy()-1
    rng=np.random.default_rng(61784)
    w=rng.multinomial(19,np.ones(19)/19,size=rep)
    return c,np.vstack([np.ones(19),w])

def mean(data,mask,c,w):
    v=np.asarray(data,float)
    use=np.asarray(mask)&np.isfinite(v)
    numerator=np.bincount(c[use],weights=v[use],minlength=19)
    denominator=np.bincount(c[use],minlength=19)
    side=w@denominator
    values=np.divide(w@numerator,side,out=np.full(len(side),np.nan),where=side>0)
    return values

def interval(x):
    q=x[1:]
    z=q[np.isfinite(q)]
    return [x[0],*np.quantile(z,[.025,.975]),len(z)]

def groups(d,definitions,targets):
    c,w=boot_matrix(d)
    rows=[]
    for label,(m,n) in definitions.items():
        assert not (m&n).any()
        for outcome,y in targets.items():
            v=mean(y,m,c,w)
            u=mean(y,n,c,w)
            rows.append([label,outcome,m.sum(),n.sum(),d.loc[m,'chrom'].nunique(),d.loc[n,'chrom'].nunique(),
                         *interval(v),*interval(u),*interval(v-u)])
    return pd.DataFrame(rows,columns=['comparison','outcome','n_a','n_b','chr_a','chr_b']+
                 [key+'_'+name for key in ['a','b','contrast'] for name in ['mean','low','high','n_boot']])

def tss():
    d=pd.read_csv(OUT/'switch_atlas.tsv',sep='\t')
    comparisons={'higher':(d.held,~d.held),'still_A':(d.in_A,~d.in_A)}
    for label,(a,b) in list(comparisons.items()):
        m=d.control_age.lt(0)&d.control_age_padj.lt(.05)
        comparisons[label+'_decline']=(a&m,b&m)
    metrics={'up':d.adult.gt(0)&d.adult_padj.lt(.05),'down':d.adult.lt(0)&d.adult_padj.lt(.05),
             'reversal':d.RNA_reversal,'logfc':d.adult}
    tab=groups(d,comparisons,metrics)
    tsv(tab,'switch_atlas_intervals.tsv')
    print(tab[tab.outcome=='up'].round(3).to_string(index=False))

def k36():
    d=pd.read_parquet(CACHE/'context25.parquet',use_threads=False)
    c,w=boot_matrix(d)
    contrasts=[]; rows=[]
    for nq in [5,3]:
        u=pd.qcut(d[UK],nq,labels=False)+1
        k=pd.qcut(d[K0],nq,labels=False)+1
        arms=[k.eq(a)&u.eq(b) for a,b in [(nq,nq),(nq,1),(1,nq),(1,1)]]
        for outcome in ['adult_total_response','all_CAC_diff','all_CC_diff','adult_gst_response','adult_mc_response','adult_hmc_response']:
            q=d[outcome]
            est=[]
            for i,a in enumerate(arms):
                use=a&q.notna()
                level=mean(q,use,c,w)
                gains=mean(q>1,use,c,w)
                rows.append([nq,i,outcome,use.sum(),int(((q>1)&use).sum()),*interval(level),*interval(gains)])
                est.append(level)
            contrasts.append([nq,outcome,*interval(est[0]-est[1]-est[2]+est[3])])
    tsv(pd.DataFrame(contrasts,columns=['n_quantiles','outcome','value','low','high','n_boot']),'k36_unadjusted.tsv')
    tsv(pd.DataFrame(rows,columns=['n_quantiles','group','outcome','n','gain_1','mean','lo','hi','n_boot',
                                    'gain_fraction','gain_lo','gain_hi','gain_nboot']),'k36_unadjusted_groups.tsv')

def orientation():
    d=pd.read_csv(OUT/'orientation_genes.tsv.gz',sep='\t')
    rows=[]
    for key,q in d.groupby('definition'):
        c,w=boot_matrix(q)
        a=mean(q.mean_ratio.gt(0),np.ones(len(q),bool),c,w)
        x=q.adult_lfc.to_numpy()
        rank=rankdata(np.column_stack([x,q.inside_shift,q.outside_shift,q.ratio_shift]),axis=0)
        # Reweight whole chromosomes using fixed original ranks as an approximation.
        def moment(y): return w@np.bincount(c,weights=y,minlength=19)
        n=moment(np.ones(len(c)))
        def rho(i):
            a,b=rank[:,0],rank[:,i]
            cov=moment(a*b)-moment(a)*moment(b)/n
            return cov/np.sqrt((moment(a*a)-moment(a)**2/n)*(moment(b*b)-moment(b)**2/n))
        u,v,z=[rho(j) for j in [1,2,3]]
        np.testing.assert_allclose(z[0],spearmanr(q.adult_lfc,q.ratio_shift).statistic)
        for out,y in [('fraction_above_zero',a),('body',u),('upstream',v),('body_minus_upstream',u-v),('ratio',z)]:
            rows.append([key,len(q),out,*interval(y)])
    tsv(pd.DataFrame(rows,columns=['subset','n','measure','estimate','lo','hi','n_boot']),'orientation_intervals.tsv')
if __name__=='__main__':
    info()
    tss();k36();orientation()
