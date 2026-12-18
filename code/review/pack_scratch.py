# code/review/pack_scratch.py
"""Release only packed duplicate scratch rows for the P12 signal calculation."""
from common import *
from pack_counts import DEST,TEMP,verify,get_input
import argparse

def main(release):
    ids=qc_samples().query("stage=='P12'").sample_id.tolist()
    assert TEMP.resolve()==W/'scratch/quant'
    n=0
    for sid in ids:
        f=get_input(P/'bigwig/quant_CG',sid)
        assert f.exists() and f.stat().st_size>0
    for chrom in AUTO:
        # verify() rechecks per-site support, coordinate matching and both measured
        # fractions against the saved BigWig data before comparing to the archive.
        data,_=verify(chrom,ids)
        key=DEST/'P12'/(chrom+'.npz')
        with np.load(key) as h:
            assert h['sample_id'].tolist()==ids
            assert np.array_equal(h['raw'],data)
        del data
        scratch=[TEMP/f'{sid}_{chrom}.npy' for sid in ids]
        assert all(not f.is_symlink() and f.is_file() and f.parent==TEMP for f in scratch)
        count=sum(f.stat().st_size for f in scratch)
        print('verified',chrom,key,hash_file(key),len(scratch),count,flush=True)
        if release:
            for f in scratch:f.unlink()
            print('released',chrom,flush=True)
            n+=count
    print('bytes released',n,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--release',action='store_true')
    main(p.parse_args().release)
