# investigations/local_rna/zero_radius.py
"""How much DNA deficit occurs with no RNA-aligned bases anywhere in wider neighborhoods?"""
from pathlib import Path
import numpy as np
import pandas as pd
from common import R,W,read,write
from tile_summary import RES,PANEL,STORE
from summarize import get_membership
from tile_additional import chromosome_jack


def main():
    x=pd.read_parquet(PANEL)
    groups=read(RES/'tile_normalization.tsv')
    base=np.zeros((len(x),16),dtype=np.int64)
    for name in groups.public_name:
        with np.load(STORE/(name+'.npz')) as z:base+=z['b'].sum(axis=1,dtype=np.int64)
    center=np.arange(-2000,2000,250)
    out=[]
    for width in [500,1000,2000,4000]:
        k=(center>=-width/2)&(center<width/2)
        zero=base[:,k].sum(axis=1)==0
        for split in ['11','22']:
            for direction in ['gain','loss']:
                for sub,scope in [('distal_outside_ring',x.distal&~x.ring_tested),
                        ('distal_outside_ring_intergenic_2kb',x.distal&~x.ring_tested&x.all_body.gt(2000))]:
                    for flag in ['both','neither']:
                        sel=np.flatnonzero(x[direction+split]&scope&x['flag_'+flag])
                        d=x.iloc[sel]
                        q=zero[sel]
                        if not (q.any() and (~q).any()):continue
                        v,lo,hi=chromosome_jack(d,np.ones(len(d)),'total_adult'+split,q)
                        for metric,a,b,c in zip(['signed_fraction','mean_DNA_selected','mean_DNA_others','mean_difference'],v,lo,hi):
                            out.append(dict(population='tile',split=split,direction=direction,subset=sub,group=flag,width=width,
                                            n=len(d),n_zero=int(q.sum()),metric=metric,effect=a,lo=b,hi=c))
    sites=read(RES/'sites.tsv').merge(read(RES/'context_M25.tsv'),on='site_id').set_index('site_id')
    with np.load(RES/'profiles.npz') as z:
        assert np.array_equal(z['site_id'],sites.index)
        base=z['base'].sum(axis=(1,2),dtype=np.int64)
        bins=z['bins'][:,0]
    d=get_membership()
    for (e,l,group),x in d.groupby(['early','late','group']):
        for sub,scope in [('distal',x.distal),('distal_intergenic_2kb',x.distal&sites.loc[x.index,'intergenic_2kb'])]:
            k=x.loc[scope]
            idx=sites.index.get_indexer(k.index)
            for width in [1000,2000,4000,10000]:
                q=base[idx][:,(bins>=-width/2)&(bins<width/2)].sum(axis=1)==0
                if not (q.any() and (~q).any()):continue
                v,lo,hi=chromosome_jack(k,np.ones(len(k)),'DNA',q)
                for metric,a,b,c in zip(['signed_fraction','mean_DNA_selected','mean_DNA_others','mean_difference'],v,lo,hi):
                    out.append(dict(population='summit',split=f'{e}{l}',direction='early_only',subset=sub,group=group,width=width,
                                    n=len(k),n_zero=int(q.sum()),metric=metric,effect=a,lo=b,hi=c))
    write(pd.DataFrame(out),RES/'RNA_zero_radius.tsv')


if __name__=='__main__':main()
