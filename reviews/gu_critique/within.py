# reviews/gu_critique/within.py
"""Secondary diagnostics: do 8mer neighbors matter within an exact six-base word?"""
from transfer import recovery,controls,KEY,RC,WORD,META,SEQ,HERE,WHOLE,SORTED,np,pd,read,write
import argparse


def residual(panel,obs,n,ids,y,rates,strand,meta):
    """Use one orientation per paired 8mer. For strand outcomes choose the same inner 6mer orientation before pooling."""
    a=KEY[6]
    # If the inner 6mer is palindromic, no preferred orientation for the pair
    # exists. Exclude these inner contexts in strand tests.
    valid=np.isfinite(rates[ids])
    if strand:valid&=a[ids]!=a[RC[ids]]
    ids=ids[valid]
    n=n[valid]
    y=y[valid]
    inv=RC[ids]
    flip=(a[ids]>a[inv])|((a[ids]==a[inv])&(ids>inv))
    canonical=np.where(flip,inv,ids)
    index=np.unique(canonical)
    w=np.bincount(canonical,weights=n)[index]
    s=np.where(flip & strand,-1.,1.)
    m=np.bincount(canonical,weights=n*y*s)[index]/w
    x=rates[index]-rates[RC[index]] if strand else (rates[index]+rates[RC[index]])/2
    z=pd.DataFrame(dict(six=a[index],eight=WORD[index],weight=w,spike=x,genome=m))
    z=z[z.groupby('six').eight.transform('size')>=2].copy()
    for col in ['spike','genome']:
        z[col+'_center']=z[col]-(z.weight*z[col]).groupby(z.six).transform('sum')/z.weight.groupby(z.six).transform('sum')
    x=z.spike_center
    y=z.genome_center
    mats=pd.DataFrame(dict(xx=x*x*z.weight,xy=x*y*z.weight,yy=y*y*z.weight)).groupby(z.six).sum()
    t=mats.sum()
    omit=t-mats
    slopes=omit.xy/omit.xx
    record=dict(panel=panel,measurement=obs,sites=int(z.weight.sum()),n8=len(z),n6=len(mats),b=t.xy/t.xx,
                r=t.xy/np.sqrt(t.xx*t.yy),min_omit=slopes.min(),max_omit=slopes.max(),
                positive_cov=(mats.xy>0).sum(),**meta)
    return record,z.assign(panel=panel,measurement=obs,**meta)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['quarter','heldout','final','late'])
    tag=p.parse_args().tag
    d=controls(tag)
    res=[];detail=[]
    grid=read(SEQ/'gu_genomic_contexts.tsv.gz')
    raw=read(HERE/'mouse.tsv.gz').groupby(['run','context_id'])[['n','plus','minus']].sum().reset_index()
    for mask in (False,True):
        r=recovery(d,8,['WT'],mask)
        for panel,g in grid.groupby('panel'):
            n=g.n.to_numpy()
            whole=g[WHOLE[:2]].mean(axis=1).to_numpy()/n
            neurons=g[SORTED[:2]].mean(axis=1).to_numpy()/n
            for label,y in [('whole',whole),('sorted',neurons),('gap',neurons-whole)]:
                out,z=residual(panel,label,n,g.context_id.to_numpy(),y,r,False,dict(mask=mask,geno='WT',run='mean'))
                res.append(out);detail.append(z)
        for row in META.itertuples():
            g=raw[raw.run==row.run]
            n=g.n.to_numpy()
            m=(g.plus-g.minus).to_numpy()/n
            r=recovery(d,8,[row.genotype],mask)
            out,z=residual('strand',row.material,n,g.context_id.to_numpy(),m,r,True,
                           dict(mask=mask,geno=row.genotype,run=row.run))
            res.append(out);detail.append(z)
    results=pd.DataFrame(res)
    print(results.query('mask==False').round(4).to_string(index=False))
    write(results,HERE/f'within_{tag}.tsv',float_format='%.9g')
    write(pd.concat(detail,ignore_index=True),HERE/f'within_words_{tag}.tsv.gz',float_format='%.9g')


if __name__=='__main__':main()
