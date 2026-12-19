# investigations/tet_reference/code/alternate_genes.py
"""Reverse the Bap1 training and test halves for the active long-gene tail test."""
from pair_genes import *

def choose(g,t,hold,ids,fold):
    p=g.loc[ids].copy()
    p['train']=t.loc[ids,'baKO_h']
    p['test']=hold.loc[ids,'baKO_h']
    p['group']=pd.qcut(p.gc56,4,labels=False)*12+pd.qcut(p.pc56,4,labels=False)*3+pd.qcut(p.length,3,labels=False)
    rank=p.groupby('group').train.rank(method='first');n=p.groupby('group').train.transform('size')
    a=p.index[rank<=n//4];b=p.index[rank>n-n//4]
    z=pd.DataFrame(dict(length=np.log(p.length),density=np.log(p.n/p.length),pc56=np.log1p(p.pc56),gc56=np.log1p(p.gc56)))
    for met in ['m','h']:
        for tag in ['p7','wt']:z[tag+met]=t[tag+'_'+met]
        for stage in ['a','e']:z[stage+met]=(t[stage+'C_'+met]+t[stage+'K_'+met])/2
    z=(z-z.mean())/z.std()
    i,j=optimal(z.loc[a],z.loc[b],100)
    pairs=pd.DataFrame(dict(fold=fold,i=a[i],j=b[j]))
    if fold==0:
        old=read(O/'raw_gene_pairs.tsv')
        assert set(pairs.i)==set(old.query("tail=='strong_loss'").id)
        assert set(pairs.j)==set(old.query("tail=='weak_loss'").id)
    return p,[(a,b,'tails'),(a[i],b[j],'pairs')],pairs

def main():
    g,d=primary();splits=split_values(g)
    ids=g.index[dict(gene_groups(g))['long_both']]
    cohorts={}
    for name in ['WT1','WT2','both']:
        y=pd.read_parquet(K/f'same_regions_{name}.parquet',filters=[('mode','=','r1_or_r2'),('window','=','gene')])
        for support,sub in y.groupby('support'):
            cohorts[name+'_'+support]=sub.set_index('id').loc[ids]
    groups=[];comparisons=[]
    for fold in [0,1]:
        p,contrast,pairs=choose(g,splits[fold],splits[1-fold],ids,fold)
        groups.append(pairs)
        for tag,x in cohorts.items():
            vals=pd.DataFrame(dict(train=p.train,test=p.test),index=ids)
            for k in ['m','h','s']:vals[k]=x['obsTK_'+k]-x['obsWT_'+k]
            assert vals.notna().all().all()
            for a,b,mode in contrast:
                def samples(ix):
                    y=vals.loc[ix]
                    draws=np.vstack([np.ones(19),BOOT])
                    n=y.groupby(p.chrom).size().reindex(AUTO,fill_value=0)
                    total=y.groupby(p.chrom).sum().reindex(AUTO,fill_value=0)
                    return draws@total.values/(draws@n.values)[:,None]
                diff=samples(a)-samples(b)
                lo,hi=np.quantile(diff[1:],[.025,.975],axis=0)
                for j,k in enumerate(vals):
                    comparisons.append(dict(fold=fold,group=mode,control=tag,n_tail=len(a),term=k,
                        strong=vals.loc[a,k].mean(),weak=vals.loc[b,k].mean(),difference=diff[0,j],lo=lo[j],hi=hi[j]))
    print('overlap',len(set(groups[0].i)&set(groups[1].i)),len(set(groups[0].j)&set(groups[1].j)))
    write(pd.concat(groups),O/'alternate_pairs.tsv')
    out=pd.DataFrame(comparisons)
    print(out.query("group=='pairs'").pivot(index=['control','fold'],columns='term',values='difference').round(3).to_string())
    write(out,O/'alternate_genes.tsv')
if __name__=='__main__':main()
