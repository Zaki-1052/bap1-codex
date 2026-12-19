# investigations/polycomb/code/conway_paths.py
"""Separate reference-specific ESC read products, with the original 61-library roster shared."""
import os
from pathlib import Path

import pandas as pd

from helpers import R, TAB, RET, SCRATCH, hash_file, read, write

PROFILE=os.environ.get('CONWAY_REFERENCE','hard')
if PROFILE not in ['hard','full']:
    raise ValueError('CONWAY_REFERENCE must be hard (two libraries only) or full (all 61)')
ROOT=RET/'conway'
PRODUCTS=ROOT if PROFILE=='hard' else ROOT/'full'
PRODUCTS.mkdir(exist_ok=True)
RUN_TEMP=SCRATCH/('conway' if PROFILE=='hard' else 'conway_full')
RUN_TEMP.mkdir(exist_ok=True)
REFERENCE_FILE=TAB/('conway_reference.tsv' if PROFILE=='hard' else 'conway_full_reference.tsv')


def mouse_index():
    d=read(REFERENCE_FILE)
    x=d[d.organism.eq('mouse')]
    loc=Path(x.loc[x.path.str.endswith('/mm10.1.bt2'),'path'].item())
    assert len(x)==6
    return loc.parent/'mm10'


def prepare():
    if PROFILE!='full':
        raise ValueError('This preparation requires CONWAY_REFERENCE=full')
    current=read(TAB/'mask_h3k27_indices.tsv')
    full=current[current.reference.eq('full')].copy()
    official=read(R/'investigations/masking/results/index_files.tsv').set_index('name')
    assert len(full)==6
    for row in full.itertuples(index=False):
        f=Path(row.path)
        assert f.stat().st_size==row.bytes and f.stat().st_mtime_ns==row.mtime
        assert official.at[f.name,'sha256']==row.sha256
    original=read(TAB/'conway_reference.tsv')
    fly=original[original.organism.eq('fly')].copy()
    assert len(fly)==6
    mouse=full.assign(organism='mouse')[fly.columns]
    merged=pd.concat([fly,mouse],ignore_index=True)
    assert merged.path.is_unique and merged.sha256.is_unique
    write(merged,REFERENCE_FILE)
    print('separate output area',PRODUCTS)
    print('matched all six unmasked index hashes',mouse_index())
    print('reference manifest',REFERENCE_FILE,hash_file(REFERENCE_FILE))


if __name__=='__main__':
    prepare()
