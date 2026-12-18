# investigations/contacts/code/check_ice.py
"""Verify which way to apply hictk stdout weights to the original counts."""
from common import *
from raw_maps import RAWDIR, cool_path
import h5py

def check(age,s):
    path=cool_path(age,s)
    native=np.load(RAWDIR/f'{age}_{s}_ice.npy')
    results=[]
    with h5py.File(path,'r') as f:
        names=f['chroms/name'].asstr()[:].tolist()
        ix=f['indexes/bin1_offset'][:]
        chrom_ix=f['indexes/chrom_offset'][:]
        for chrom in ['chr10','chr1','chr19']:
            k=names.index(chrom)
            lo,hi=chrom_ix[k:k+2]
            w=native[lo:hi]
            valid=np.isfinite(w)&(w>0)
            sums=np.zeros((3,len(w)))
            for offset in range(lo,hi,4096):
                u,v=ix[offset],ix[min(hi,offset+4096)]
                a=f['pixels/bin1_id'][u:v].astype(np.int32)-int(lo)
                b=f['pixels/bin2_id'][u:v].astype(np.int32)-int(lo)
                x=f['pixels/count'][u:v]
                ok=(b<len(w))&(b-a>=2)
                a,b,x=a[ok],b[ok],x[ok]
                ok=valid[a]&valid[b]
                a,b,x=a[ok],b[ok],x[ok]
                ww=w[a]*w[b]
                for i,y in enumerate([x,x/ww,x*ww]):
                    for g in [a,b]:
                        sums[i]+=np.bincount(g,weights=y,minlength=len(w))
            cv=sums[:,valid].std(axis=1)/sums[:,valid].mean(axis=1)
            rec=(age,s,chrom,valid.sum(),len(w),*cv)
            print(rec)
            assert cv[1]<.01 and cv[2]>cv[0]>.1
            results.append(rec)
    return results
if __name__=='__main__':
    info()
    if len(sys.argv)>1: check(*sys.argv[1:])
    else:
        rows=[row for age in AGES for s in SAMPLES for row in check(age,s)]
        tsv(pd.DataFrame(rows,columns=['age','sample','chrom','n_valid','n','raw_cv','divided_cv','multiplied_cv']),
            'ice_marginals.tsv')
