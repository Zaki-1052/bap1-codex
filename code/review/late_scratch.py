# code/review/late_scratch.py
"""Verify every requested adult count independently of old B1 BigWigs before releasing duplicate scratch."""
from pack_counts import *
import argparse

def check(release):
    audit=R/'investigations/counts/results'
    assert TEMP.resolve()==W/'scratch/quant'
    ids=qc_samples().query("stage=='adult'").sample_id.tolist()
    assert len(ids)==8
    sources=read(audit/'sources.tsv').set_index('sample_id')
    inputs=read(audit/'aligned.tsv').set_index('chrom')
    for name in ids:
        f=Path(sources.loc[name,'path'])
        assert f==get_input(P/'quant_CG_adult',name) and hash_file(f)==sources.loc[name,'sha256']
    files=[]
    for chrom in AUTO:
        archive=DEST/'adult'/(chrom+'.npz')
        assert hash_file(archive)==inputs.loc[chrom,'sha256']
        with np.load(archive) as h,np.load(C/f'{chrom}.npz') as g:
            assert h['sample_id'].tolist()==ids and h['fields'].tolist()==['num_mC','num_hmC','num_modC','num_C','num_total']
            raw=h['raw'];pos=g['pos']
        for j,sid in enumerate(ids):
            s=TEMP/f'{sid}_{chrom}.npy'
            assert s.resolve()==s and s.is_file() and s.parent==TEMP
            x=np.load(s,allow_pickle=False)
            k=np.searchsorted(pos,x[:,0]-1)
            assert np.array_equal(x[:,0]-1,pos[k])
            assert np.array_equal(x[:,1:],raw[k,j,:])
            assert np.array_equal(raw[:,j,:].sum(axis=0),x[:,1:].sum(axis=0))
            files.append(s)
        print(chrom,'checked',len(pos),'positions',len(ids),'libraries',flush=True)
    assert len(set(files))==152
    size=sum(f.stat().st_size for f in files)
    print('verified disposable copies',size,flush=True)
    if release:
        for s in files:s.unlink()
        print('released',size,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--release',action='store_true')
    check(p.parse_args().release)
