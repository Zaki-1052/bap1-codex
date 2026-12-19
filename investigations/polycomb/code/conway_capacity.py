# investigations/polycomb/code/conway_capacity.py
"""Use the ninth worker for mapping when the next ESC preparation is already done."""
from pathlib import Path
import os

import pandas as pd

from helpers import TAB,hash_file,read

LIMIT=9
VALIDATED=[TAB/'conway_parallel_full_2_4_5_6_7.tsv',TAB/'conway_parallel_full_3_8.tsv']
OTHER={2:6,4:4,7:1}


def tested():
    # The same two short, staggered sections were compared with the one-
    # thread baseline. Require exact identity by species, across all layouts.
    combined=pd.concat([read(f) for f in VALIDATED],ignore_index=True)
    for species in ['mouse','fly']:
        d=combined[combined.species==species]
        assert sorted(d.n_threads)==list(range(2,9))
        for k in ['spots','reported','unique','suppressed','labels_sha','sam_sha']:
            assert d[k].nunique()==1,(species,k)
        assert (d.spots==5000).all()
    return set(combined.n_threads)


def workers(ordinary,following,ready):
    # Ordinary 2 means normal 3 + paired 2 + foreground 1 are reserved.
    # Ordinary 4 reserves up to 3 for the remaining read job plus 1.
    # Ordinary 7 leaves 1 foreground worker after both read jobs.
    assert ordinary in OTHER
    staging=int(following is not None)
    extra=int(ready and not staging)
    assert ordinary+staging+extra+OTHER[ordinary]<=LIMIT
    return ordinary+extra


if __name__=='__main__':
    assert os.environ['CONWAY_REFERENCE']=='full'
    for f in VALIDATED:
        print(f,hash_file(f))
    proven=tested()
    for ordinary in OTHER:
        for stage in [None,'archive','trim']:
            for ready in [False,True]:
                n=workers(ordinary,stage,ready)
                assert n in proven
                assert n+int(stage is not None)<=ordinary+1
                print('ordinary',ordinary,'stage',stage,'ready',ready,'mapper',n,
                      'total allocated',n+int(stage is not None)+OTHER[ordinary])
    print('All worker combinations within allocation and independently checked on 5,000 pairs.')
