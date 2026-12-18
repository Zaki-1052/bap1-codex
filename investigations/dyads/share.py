# investigations/dyads/share.py
"""Contrast the hydroxymethylated share at the same dyad, weighted by the product of the two sums."""
from contrasts import *
from itertools import product

def dot(x,a,b):
    # Inputs stored in alternating 5mCG, 5hmCG order. Make the bilinear form explicit.
    m=np.kron(a,[1.,0.])
    u=np.kron(a,[0.,1.])
    n=np.kron(b,[1.,0.])
    v=np.kron(b,[0.,1.])
    return (m+u)@x@(n+v), u@x@(n+v), (m+u)@x@v


def main():
    meta,packed=load('fractions')
    records=[]
    paired=[]
    group=[Z[j:j+4].mean(axis=0) for j in [0,4,8,12]]
    for header,mean,book in groups(meta,packed):
        if header['series']!='all':continue
        levels=mean.reshape(len(mean),16,2)
        for tag,i,j in [('P12',0,1),('adult',2,3),('control_age',0,2),('mutant_age',1,3)]:
            a=group[i]
            b=group[j]
            assert (a*b==0).all()
            quantities={}
            for key,G in [('whole',mean[:,:,None]*mean[:,None,:]),('locus',book['locus']),('dyad',book['site'])]:
                denom,p,t=dot(G,a,b)
                assert (denom>0).all()
                x=100*p/denom
                y=100*t/denom
                assert x.min()>=0 and x.max()<=100 and y.min()>=0 and y.max()<=100
                quantities[key]=(x,y)
                r=dict(**header,contrast=tag,weight=key,left=x[0],right=y[0],avg_sum_product=denom[0],
                       **interval(y-x))
                records.append(r)
                if key=='dyad':
                    for first,second in product(np.flatnonzero(a),np.flatnonzero(b)):
                        d0,w0,w1=dot(G[0],Z[first],Z[second])
                        assert d0>0
                        paired.append(dict(**header,contrast=tag,first=BIO.sample_id.iloc[first],second=BIO.sample_id.iloc[second],
                            same_sex=BIO.sex.iloc[first]==BIO.sex.iloc[second],same_batch=BIO.batch.iloc[first]==BIO.batch.iloc[second],
                            difference=100*(w1-w0)/d0,avg_sum_product=d0))
    results=pd.DataFrame(records)
    verify=pd.DataFrame(paired)
    keys=['panel','window','contrast']
    f=verify.groupby(keys).agg(pair_min=('difference','min'),pair_max=('difference','max'),
        n_positive=('difference',lambda a:(a>0).sum()),pair_n=('difference','size')).reset_index()
    u=results.loc[results.weight=='dyad'].merge(f,on=keys,validate='one_to_one')
    assert u.pair_n.eq(16).all() and (u.value>=u.pair_min).all() and (u.value<=u.pair_max).all()
    write(results,TAB/'share_estimands.tsv',float_format='%.10g')
    write(verify,TAB/'share_library_pairs.tsv.gz',float_format='%.10g')
    write(u,TAB/'share_dyads.tsv',float_format='%.10g')
    print(u.query("contrast=='adult' and panel in ['atac_loss','atac_gain','genes','grid','ub_gain','ring_gain','frank_Late','P20_Q5']")[[
        'panel','window','n','left','right','value','lo','hi','pair_min','pair_max','n_positive']].round(3).to_string(index=False))


if __name__=='__main__':main()
