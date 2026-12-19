# investigations/state_mixture/code/common.py
"""Project paths, immutable sample order and shared I/O."""
import hashlib
import os
from pathlib import Path
import platform
import importlib.metadata as im

# Keep affinity to at most two logical CPUs including any native solver threads.
if hasattr(os, 'sched_getaffinity'):
    allowed = sorted(os.sched_getaffinity(0))
    if len(allowed) > 2:
        cpus = os.environ.get('MIX_CPUS')
        use = [int(x) for x in cpus.split(',')] if cpus else allowed[-2:]
        assert 1 <= len(use) <= 2 and set(use) <= set(allowed)
        os.sched_setaffinity(0, use)

import numpy as np
import pandas as pd
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

W = Path(os.environ['WORK'])
R = Path(os.environ['RESEARCH'])
K = Path(os.environ['SB'])
HERE = Path(__file__).resolve().parents[1]
OUT = HERE / 'results'
F = HERE / 'figures'
PREP = R / 'investigations'
LINEAGE = PREP / 'lineage/results'
A = PREP / 'acquisition/results'
MASKS = PREP / 'masking/results'
RAW = W / 'retained/lineage'
AGE = ['P04','P07','P14','P63']
AUTO = [f'chr{k}' for k in range(1,20)]
NREF = 261642
DAYS = {'March':'2025-03-10','July':'2025-07-31'}
EARLIER = ['P04pro','P04diff','P04mat','P07pro','P07diff','P07mat','P14diff','P14mat']
OTHER = ['IntEarly','IntLate','Micro','OPC','Oligo','Purkinje','UBC','Vascular','Bergmann','Astro']
GC = 'P63mat'
STATES = [GC, *EARLIER, *OTHER]
CELL_TYPES = {
    'P04pro':'GCP_postnatal', 'P04diff':'GC_diff_P4P7', 'P04mat':'GC_mature_P4P7',
    'P07pro':'GCP_postnatal', 'P07diff':'GC_diff_P4P7', 'P07mat':'GC_mature_P4P7',
    'P14diff':'GC_diff_P14', 'P14mat':'GC_mature_P14','P63mat':'GC_mature_P63',
    'IntEarly':'Interneuron_early', 'IntLate':'Interneuron_late','Micro':'Microglia',
    'OPC':'OPC','Oligo':'Oligodendrocyte','Purkinje':'PC','UBC':'UBC_mature',
    'Vascular':'Vascular','Bergmann':'astro_Bergmann','Astro':'astro_parenhymal'
}
ASSAYS = ['end','end_dup','mid','end_short','end_long','end_raw']
SPLITS = ['11','22']
DIST = [250,500]
# No reference marker may lie within 5 kb (center-to-center) of ANY tail or R site.
AWAY = 5000
NAMES = [f'ATAC{gt}{i}' for gt in ['ctrl','mut'] for i in range(1,7)]
BULK = np.array([0]*6+[1]*6,bool)
BATCH = np.tile([0]*3+[1]*3, 2)


def readtab(path, **kwargs):
    return pd.read_csv(path, sep='\t', low_memory=False, **kwargs)


def write(df, name):
    path = OUT / name
    df.to_csv(path, sep='\t', float_format='%.12g', na_rep='NA', index=False)
    print(path.name, df.shape, flush=True)


def save(df, path):
    path = Path(path)
    dest = path.with_suffix('.part')
    df.to_parquet(dest, index=False, compression='zstd')
    dest.replace(path)
    print(path.name, df.shape, sha(path), flush=True)


def parquet(path, columns=None):
    return pd.read_parquet(path, columns=columns, use_threads=False)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def relocated(path):
    src = Path(path)
    root = Path('/data2/codex/work')
    return W / src.relative_to(root) if src.is_relative_to(root) else src


def versions():
    print(platform.platform(), platform.python_version(), flush=True)
    for p in ['pandas','numpy','pyarrow','scipy','matplotlib','pysam']:
        print(p, im.version(p))
    if hasattr(os,'sched_getaffinity'):
        print('Allowed CPUs', sorted(os.sched_getaffinity(0)))


def bulk():
    x = readtab(A/'counts_base.tsv')
    x = x.loc[x.mark.eq('atac')].set_index('name').loc[NAMES].reset_index()
    assert len(x)==12 and x['sample'].is_unique and x.name.is_unique
    assert x.sex.eq('male').all() and x.assembly.eq('lab').all() and x.included.all()
    assert x.stage.eq('adult').all() and x['gt'].isin(['mut','ctrl']).all()
    np.testing.assert_array_equal(x['gt'].eq('mut'),BULK)
    np.testing.assert_array_equal(x.collection,[list(DAYS.values())[i] for i in BATCH])
    return x


def positions():
    x = parquet(OUT/'elements.parquet')
    assert x.order.is_unique and len(x)==258052
    return x


def reference_index():
    z = readtab(RAW/'samples.tsv')
    assert z.key_id.is_unique and z.n.sum()==91922 and len(z)==466
    assert (RAW/'counts.i4').stat().st_size==4*NREF*len(z)
    return z, np.memmap(RAW/'counts.i4', mode='r', dtype='<i4', shape=(len(z),NREF))


def class_index():
    lib = readtab(OUT/'states.tsv')
    assert lib.state.unique().tolist()==STATES
    return lib


def normal_counts(x, sex='both', fine=False):
    # Pseudobulks unscaled until an analysis-specific anchor universe is fixed.
    z, counts = reference_index()
    m = class_index()
    r = {}
    for s, block in m.groupby('state',sort=False):
        keep = block if sex=='both' else block[block.Sex==sex]
        assert len(keep)==(2 if sex=='both' else 1)
        ids = keep['row'].to_numpy()
        np.testing.assert_array_equal(keep.key_id,z.key_id.iloc[ids])
        r[s] = counts[ids][:,x.order].sum(0,dtype=np.int64)
    if fine:
        q = readtab(OUT/'pseudotime.tsv')
        q['state'] = q['level']+'Q'+q['quarter'].astype(str)
        a = np.memmap(K/'fine.i4',mode='r',dtype='<i4',shape=(len(q),NREF))
        for s,block in q.groupby('state',sort=False):
            keep = block if sex=='both' else block[block.Sex==sex]
            assert len(keep)==(2 if sex=='both' else 1)
            r[s] = a[keep.index][:,x.order].sum(0,dtype=np.int64)
        for s in q['level'].unique():
            assert np.array_equal(r[s],sum(r[s+'Q'+str(i)] for i in range(1,5)))
    return pd.DataFrame(r)


def bulk_counts(assay='end', table='elements'):
    z = parquet(OUT/f'{table}_{assay}.parquet', ['id', *NAMES])
    assert np.array_equal(z.id,np.arange(len(z)))
    return z[NAMES].to_numpy(dtype=float)


def tables():
    w = parquet(A/'windows.parquet', columns=['chrom','start','end','center','distal',
                'gain11','loss11','gain22','loss22','flag_both','flag_neither','flag_ac_loss',
                'cre_order','cre_distance','ac_d','ring_d','k4_d'])
    r = parquet(A/'ring_early_only.parquet', columns=['chrom','center','early','late',
                'distal','row','group','cre_order','cre_distance','nearest_name'])
    assert len(w)==131550 and len(r)==2751
    assert not w.duplicated(['chrom','start']).any()
    assert np.array_equal(w.end,w.start+500) and np.array_equal(w.center,w.start+250)
    assert set(r.group)=={'R_gain','R_below'}
    assert not r.duplicated(['chrom','center','early','late']).any()
    assert not (w.flag_both & w.flag_neither).any()
    for s in SPLITS:
        assert not (w['gain'+s]&w['loss'+s]).any()
    return w,r
