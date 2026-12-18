# investigations/contacts/code/common.py
"""Common input locations and small read-only helpers."""
from pathlib import Path
import os
import hashlib
import sys
from importlib.metadata import version
import numpy as np
import pandas as pd

ROOT = Path(os.environ['CONTACTS'])
LAB = Path(os.environ['LAB_RS'])
REPOS = Path(os.environ['REPOS'])
MAR = REPOS / 'mariner_hi-c'
HIC = LAB / 'hic'
COOL = HIC / 'cool'
TADS = MAR / 'tads'
PAPER = COOL / 'paper'
F4 = PAPER / 'Figure4_development'
MARKS = COOL / 'cooltools/mark_saddle/diffbind_rep/fullpeak_diffbind'
BWS = HIC / 'ref_bigwigs'
ANNOT = LAB / 'workdir/Func_annotation_v2'
PEAKS = ANNOT / 'subtracted_bedfiles/consensus'
OUT = ROOT / 'results'
FIG = ROOT / 'figures'
CACHE = Path(os.environ['CACHE_CONTACTS'])
ABC = MAR / 'abc'
CONTROLS = ['ctrl_M1', 'ctrl_M2', 'ctrl_M3']
MUTANTS = ['mut_M1', 'mut_M2', 'mut_M3']
SAMPLES = CONTROLS + MUTANTS
AGES = ['P13','adult']
AUTOS = [f'chr{i}' for i in range(1, 20)]
RES = 5000
RNA = {'adult': TADS / 'adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx',
       'P13': TADS / 'young_timepoint_rna-seq-Bap1Math1paired_ctrl_mut_Results.xlsx'}

def info():
    print(sys.version)
    print(' '.join(f'{s}={version(s)}' for s in [
        'numpy','pandas','scipy','scikit-learn','openpyxl','pyBigWig','h5py','statsmodels',
        'matplotlib','pyarrow','bioframe']))

def tsv(data, name):
    data.to_csv(OUT / name, sep='\t', index=False, na_rep='NA', float_format='%.10g',
                compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)

def file_index(paths,name):
    rows=[]
    for fn in sorted(set(map(Path,paths))):
        with fn.open('rb') as src:
            digest = hashlib.file_digest(src, 'sha256').hexdigest()
        rows.append((fn,fn.stat().st_size,digest))
    tsv(pd.DataFrame(rows, columns=['path','bytes','sha256']),name)

def homer_file(age):
    return HIC / 'Homer_ref' / f'{age}_compartments.txt'

def homer(age):
    """Read the six labeled 25 kb PC1 tracks, checking header order and KO-control direction."""
    path=homer_file(age)
    header = pd.read_csv(path,sep='\t',nrows=0).columns
    pos=header.get_loc('Difference')
    columns=list(header[pos-6:pos])
    for label,col in zip(SAMPLES, columns,strict=True):
        assert f'/{label}/' in col and 'PC1' in col, (path, col)
    d=pd.read_csv(path,sep='\t',usecols=['seqnames','start','end','Difference',*columns],
                  dtype={'seqnames':str}).rename(columns={'seqnames':'chrom',**dict(zip(columns,SAMPLES))})
    d=d.loc[d.chrom.isin(AUTOS)].copy()
    for c in [*SAMPLES,'Difference','start','end']:
        d[c]=pd.to_numeric(d[c],errors='raise')
    d['ctrl']=d[CONTROLS].mean(axis=1)
    d['mut']=d[MUTANTS].mean(axis=1)
    d['change']=d['mut']-d['ctrl']
    print(age, 'HOMER autosomal bins', len(d), 'missing per library', d[SAMPLES].isna().sum().values,
          'largest discrepancy vs reported difference', (d.change-d.Difference).abs().max())
    assert (d.change-d.Difference).abs().max() < 0.0011
    assert d[['chrom','start']].duplicated().sum()==0
    assert ((d.start%25000)==0).all() and (d.end-d.start==25000).all()
    return d

def read_bed(path):
    return pd.read_csv(path,sep='\t',header=None,names=['chrom','start','end'],usecols=[0,1,2],
                       comment='#',dtype={'chrom':str,'start':'int64','end':'int64'})

def get_mask():
    """Canonical BED intervals. Combine the lab blacklist, ENCODE mm10 v2 and Cre regions."""
    import bioframe as bf
    return bf.merge(pd.concat([read_bed(TADS/f) for f in [
        '250123blacklist.bed','mm10-blacklist.v2.bed','cre_artifact_blacklist.bed']],ignore_index=True))

def clear(d,mask=None):
    """Half-open intervals that do not intersect the mask, in input order."""
    import bioframe as bf
    return bf.count_overlaps(d[['chrom','start','end']].reset_index(drop=True),
                             get_mask() if mask is None else mask)['count'].to_numpy()==0

def merged_bw(age, mark, genotype):
    if age=='P13': return BWS / f'P12_{mark}_{genotype}.bw'
    assert age == 'adult'
    if mark=='ATAC': return BWS / f'ATAC{genotype}.bw'
    return BWS / f'{mark}{genotype.capitalize()}.bw'

def track_values(intervals,path):
    """Exact base-pair weighted mean. Divide by full width and return coverage separately."""
    import pyBigWig
    df=intervals[['chrom','start','end']].reset_index(drop=True)
    assert (df.start<df.end).all()
    assert (df.start>=0).all()
    val=np.zeros(len(df))
    cover=np.zeros(len(df))
    with pyBigWig.open(str(path)) as bw:
        lengths=bw.chroms()
        for chrom,sub in df.groupby('chrom',sort=False):
            assert lengths[chrom] >= sub.end.max(), (path,chrom,lengths[chrom],sub.end.max())
            iv=bw.intervals(chrom)
            if iv is None: raise ValueError((path,chrom,'no records'))
            s,e,v=(np.asarray(a) for a in zip(*iv))
            assert (s[1:]>=e[:-1]).all() and np.isfinite(v).all()
            def cumsum_at(x, y):
                p=np.searchsorted(s,x,side='left')-1
                n=np.maximum(p,0)
                return np.where(p>=0, np.r_[0, np.cumsum(y*(e-s),dtype=float)][n] +
                                y[n]*np.minimum(x-s[n],e[n]-s[n]),0)
            for result,y in [(val,v),(cover,np.ones_like(v))]:
                a=sub.start.to_numpy()
                b=sub.end.to_numpy()
                result[sub.index]=(cumsum_at(b,y)-cumsum_at(a,y))/(b-a)
            del iv,s,e,v
    assert np.all((cover>=0)&(cover<=1))
    return val,cover
