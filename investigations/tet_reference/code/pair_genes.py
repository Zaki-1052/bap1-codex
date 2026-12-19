# investigations/tet_reference/code/pair_genes.py
"""A more restrictive pairing because coarse strata left mean differences."""
from transfer_genes import *
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

def optimal(a,b,n):
    cost=cdist(a,b,metric='sqeuclidean')
    # Dummy rows and columns force exactly n real pairs at minimum total cost.
    k=len(cost)
    assert cost.shape==(k,k)
    mat=np.zeros((2*k-n,2*k-n))
    mat[:k,:k]=cost;mat[k:,k:]=np.inf
    i,j=linear_sum_assignment(mat)
    both=(i<k)&(j<k)
    assert both.sum()==n
    return i[both],j[both]

def main():
    g,d=primary();f,v=split_values(g)
    p=split_panels()
    features=pd.DataFrame(dict(log_length=np.log(p.length),log_density=np.log(p.n/p.length),log_gc=np.log1p(p.gc56),log_pc=np.log1p(p.pc56)))
    for age in ['wt','p7']:
        for mark in ['m','h']:features[age+'_'+mark]=f[age+'_'+mark]
    for age in ['a','e']:
        for mark in ['m','h']:features[age+'_'+mark]=(f[age+'C_'+mark]+f[age+'K_'+mark])/2
    z=(features-features.mean())/features.std()
    a=p.index[p['tail']=='strong_loss']; b=p.index[p['tail']=='weak_loss']
    i,j=optimal(z.loc[a],z.loc[b],100)
    rows=[]
    for rank,(ix,jx) in enumerate(zip(a[i],b[j])):
        for k in [ix,jx]:
            rows.append(dict(pair=rank,id=k,tail=p.at[k,'tail'],name=p.at[k,'name'],chrom=p.at[k,'chrom'],start=p.at[k,'start'],end=p.at[k,'end'],**features.loc[k],**p.loc[k,['train','test','train_pc','test_pc']]))
    out=pd.DataFrame(rows)
    pairs=out.groupby('tail')[features.columns].mean()
    bal=pd.DataFrame(dict(before=(features.loc[a].mean()-features.loc[b].mean())/features.std(),after=(pairs.loc['strong_loss']-pairs.loc['weak_loss'])/features.std(),reference_sd=features.std()))
    print(out.groupby('tail').mean(numeric_only=True).to_string())
    print(bal)
    write(out,O/'raw_gene_pairs.tsv')
    write(bal.rename_axis('variable').reset_index(),O/'raw_gene_balance.tsv')
if __name__=='__main__':main()
