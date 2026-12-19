# investigations/polycomb/code/conway_parallel_full.py
"""Verify thread-count changes against the original one-thread SAM on the unmasked reference."""
import argparse
import hashlib
import os
import resource

import numpy as np
import pandas as pd

from conway_verify import BASE_DIR, DT, PROFILE, TAB, align, fragment_file, hash_file, reference, write
from helpers import SCRATCH,read


def main(threads):
    assert PROFILE=='full' and len(set(threads))==len(threads)
    assert len(os.sched_getaffinity(0))==1
    original=SCRATCH/'conway'/'pilot'
    mates=[original/f'mate{x}.fq' for x in [1,2]]
    tab=read(TAB/'conway_full_probe.tsv').query("run=='SRR13204623'").iloc[0]
    assert hash_file(mates[0])==tab.first_mate and hash_file(mates[1])==tab.second_mate
    mouse=BASE_DIR/'pilot'/'mouse.sam'
    assert hash_file(mouse)==tab.full_v1_sha
    rows=[]
    print('CPU affinity',sorted(os.sched_getaffinity(0)),flush=True)
    for species,sam in [('fly',original/'fly.sam'),('mouse',mouse)]:
        truth=np.sort(reference(sam,species),order='spot')
        digest=hashlib.sha256(truth.tobytes()).hexdigest()
        for n in threads:
            folder=BASE_DIR/f'parallel_full_{n}'
            folder.mkdir(exist_ok=True)
            combined=[]
            for offset,size in [(0,2147),(2147,2853)]:
                note=align(mates,folder,species,offset,size,n)
                x=np.fromfile(fragment_file(folder,species,offset),dtype=DT)
                assert len(x)==note['mapped']+note['suppressed']
                combined.append(x)
            q=np.sort(np.concatenate(combined),order='spot')
            np.testing.assert_array_equal(q,truth)
            assert hashlib.sha256(q.tobytes()).hexdigest()==digest
            peak=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
            print(species,n,'exact agreement',len(q),'peak RSS KiB',peak,flush=True)
            rows.append(dict(species=species,n_threads=n,spots=5000,reported=len(q),unique=(q['ch']>0).sum(),
                         suppressed=(q['ch']==0).sum(),labels_sha=digest,sam_sha=hash_file(sam),
                         cumulative_max_rss_kib=peak))
    write(pd.DataFrame(rows),TAB/('conway_parallel_full_'+'_'.join(map(str,threads))+'.tsv'))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('threads',nargs='+',type=int)
    main(a.parse_args().threads)
