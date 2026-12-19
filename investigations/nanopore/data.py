# investigations/nanopore/data.py
"""File layout, immutable input checks and loading aligned strand-specific observations."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from common import R,W,AUTO,FA,LENGTHS,hash_file,read,write

PROJ=Path(__file__).resolve().parent
TAB=PROJ/'results'
FIG=PROJ/'figures'
KEEP=Path(os.environ['KEEP'])
DL=Path(os.environ['DL'])
TMP=Path(os.environ['TMPDIR'])
SEQ=R/'investigations/sequence/results'
SOURCE=W/'retained/sequence'
ACQ=R/'investigations/acquisition/results'
SAMPLES=read(TAB/'samples.tsv')['sample'].tolist()
assert SAMPLES==['GSM8582102','GSM8582103','GSM8582104','GSM8582105']
MOUSE_NAMES=['CBM2','CBM3']
LABELS=['A','B','TM','TH','E1','E2','D1','gc','extra_cg']
COUNT_FIELDS=['H','M','C','del','fail','diff','nocall']
LIBRARIES=['2_1','2_2','3_1','3_2']


def verify(path,table,key='name',field='sha256',value=None):
    records=read(table)
    if value is None: value=path.name
    expected=records.loc[records[key]==value,field].item()
    assert hash_file(path)==expected,(path,expected)
    return path


def profiles():
    path=verify(SOURCE/'profiles.npz',SEQ/'profile_hash.tsv',key='path')
    with np.load(path) as f:
        assert f['labels'].tolist()==LABELS
        assert f['styles'][0]=='primary' and f['styles'][-2:].tolist()==['forward','reverse']
        words,rev,zscores,risk=f['words'],f['complement'],f['profiles'],f['risk']
    assert len(words)==len(np.unique(words))==4096
    rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
    np.testing.assert_array_equal([rc(x) for x in words],words[rev])
    np.testing.assert_allclose(zscores[-2],zscores[-1,rev],rtol=0,atol=1e-12)
    return words,rev,zscores,risk


def grid(chrom):
    path=verify(SOURCE/f'{chrom}.npz',SEQ/'grid.tsv','chrom',value=chrom)
    with np.load(path) as f:
        return f['pos'].astype('i4'),f['codes'],f['shifted'],f['cg_at_shift']


def get_map(chrom):
    path=verify(KEEP/'map'/f'{chrom}.npz',TAB/'mapping.tsv','chrom',value=chrom)
    with np.load(path) as f:
        return f['pos10'],f['pos39'],f['strand'],f['visible'],f['full_visible']


def get_count(chrom,sample):
    path=verify(KEEP/sample/f'{chrom}.npz',TAB/(sample+'_counts.tsv'),'chrom',value=chrom)
    with np.load(path) as f:
        assert f['fields'].tolist()==COUNT_FIELDS and str(f['sample'])==sample
        return f['counts']


def counts(chrom):
    # Output is indexed by mm10 dyad, library, mm10 strand (+ then -), number of calls by field.
    return np.stack([get_count(chrom,sample) for sample in SAMPLES],axis=1)
