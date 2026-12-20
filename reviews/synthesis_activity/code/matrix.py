# research/reviews/synthesis_activity/code/matrix.py
"""Make a portable table of filtered midpoints at externally defined summits."""
import hashlib
import os
from datetime import datetime, timezone
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import scipy

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / 'results'
R = Path(os.environ['RESEARCH'])
W = Path(os.environ['WORK'])
AUD = R / 'reviews/opus_audit'
OLD = AUD / 'astra_timing/results/counts'
NUC = R / 'investigations/nuclear/results'
DEV = R / 'investigations/development/results'
FRAG = R / 'investigations/fragments/results'
pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def stamp(*args):
    print(datetime.now(timezone.utc).isoformat(), *args, flush=True)


def sha(path, method='sha256'):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, method).hexdigest()


def read(path, columns=None):
    return pd.read_csv(path, sep='\t', usecols=columns)


def positions():
    frank = read(DEV/'frank_sites.tsv.gz', ['chrom','center','clean','distal','ac_class'])
    assert len(frank) == 111795
    frank = frank[frank.clean & frank.distal].copy()
    frank['source_index'] = frank.index
    frank['panel'] = 'frank'
    frank = frank.rename(columns={'ac_class': 'label'}).drop(columns=['clean','distal'])
    atlas = read(NUC/'normal_lineage_scores.tsv.gz', ['chrom','center','source_index'])
    atlas['panel'] = 'lineage'
    atlas['label'] = 'atlas'
    assert len(frank) == 84977 and len(atlas) == 36419
    sites = pd.concat([frank,atlas], ignore_index=True)
    assert not sites.duplicated(['panel','source_index']).any()
    idx = ['panel','source_index','chrom','center','label']
    prior = read(OLD/'counts_unique.tsv.gz').set_index(idx)
    ii = pd.MultiIndex.from_frame(sites[idx]).get_indexer(prior.index)
    assert (ii >= 0).all() and len(ii)==46929
    return sites, prior, ii


def specimens():
    cols = ['public_name','run_accession','age','sex','collection_date']
    m = read(FRAG/'public_metadata.tsv', cols).set_index('public_name')
    s = read(R/'investigations/temporal_order/results/libraries.tsv').set_index('name')
    assert s.index.is_unique and m.index.is_unique and len(s)==38
    s = s.join(m.rename(columns={'age':'sample_age'}), how='left')
    assert (s.date==s.collection_date).all()
    assert (s.groupby(['mark','age','date','genotype']).size().unstack().diff(axis=1).iloc[:,1]==0).all()
    assert (s.index.str.contains('Mut')==s.genotype.eq('mut')).all()
    assert (s.index.str.contains('Early')==s.age.eq('P12')).all()
    return s.drop(columns=['path','collection_date']).sort_index()


def fragment_source(tag, r):
    if r.age == 'adult':
        path = W/'retained/fragments'/(r.run_accession+'.parquet')
        import json
        rec = json.loads((FRAG/(r.run_accession+'_complete.json')).read_text())
        assert rec['label']==tag and sha(path)==rec['sha256']
    elif r.mark == 'ac':
        path = W/'retained/fragments/original'/(tag+'.parquet')
        assert sha(path)==read(OLD/'libraries.tsv').set_index('sample').loc[tag,'sha256']
    elif r.mark == 'ub':
        path = W/'retained/opus/fragments'/(tag+'.parquet')
        records = AUD/'fix_rerun/results/fragments_validation.tsv'
        m = read(records).set_index('library')
        assert m.loc[path.name,'pass'] and sha(path, 'md5') == m.loc[path.name,'md5_new']
    else:
        raise ValueError((tag,r))
    return path


def midpoints(path):
    data = pd.read_parquet(path, columns=['ch','left','span','mapq'], use_threads=False)
    assert data.notna().all().all() and data.ch.between(1,19).all() and data.span.between(1,65535).all()
    data = data[data.mapq>=30].drop_duplicates(['ch','left','span'])
    chrom = data.ch.to_numpy(np.int32)
    mid = data.left.to_numpy(np.int64) + (data.span.to_numpy(np.int64)-1)//2
    assert mid.min()>=0 and mid.max()<250_000_000
    return chrom, mid


def count(path, sites, mark):
    ch, mid = midpoints(path)
    assert set(sites.chrom)=={f'chr{i}' for i in range(1,20)}
    core = np.zeros(len(sites), dtype=np.int32)
    outer = np.zeros_like(core)
    # H3K27ac flanks estimate local background. H2AK119ub flanks cover its most informative shoulder.
    inner,outer_edge = {'ac':(2000,10000),'ub':(1000,3000)}[mark]
    for chrom, idx in sites.groupby('chrom').indices.items():
        center = sites.center.to_numpy(np.int64)[idx]
        x = np.sort(mid[ch==int(chrom[3:])])
        def within(w):
            return x.searchsorted(center+w+1)-x.searchsorted(center-w)
        core[idx] = within(500)
        outer[idx] = within(outer_edge)-within(inner)
        # Audit with an inclusive interval comparison, once per autosome and library.
        trial = len(idx)//2
        distance = np.abs(x-center[trial])
        assert (distance<=500).sum()==core[idx[trial]]
        assert ((distance>inner)&(distance<=outer_edge)).sum()==outer[idx[trial]]
    return len(mid),core,outer


def main():
    stamp('Python',sys.version,'numpy',np.__version__,'pandas',pd.__version__,'pyarrow',pa.__version__,'scipy',scipy.__version__)
    sites, prior, ii = positions()
    libs = specimens()
    pri_lib = read(OLD/'libraries.tsv').set_index('sample')
    assert set(libs.index[libs.mark=='ac'])==set(prior.columns)
    assert set(pri_lib.index)==set(prior.columns)
    records = []
    arrays = {}
    for sample,r in libs.iterrows():
        path = fragment_source(sample,r)
        total,core,outer = count(path, sites, r.mark)
        assert 0.90 < r.readable_total/total < 1.01
        if r.mark=='ac':
            np.testing.assert_array_equal(prior[sample], core[ii])
            assert total==pri_lib.loc[sample,'total_unique']
        records.append(dict(sample=sample, **r.to_dict(), total=total, fragment_file=str(path.relative_to(W)), sha256=sha(path)))
        arrays[sample] = core
        arrays[sample+'_outer'] = outer
        stamp(sample,total,'input',path,'counts checked')
    table = pd.concat([sites,pd.DataFrame(arrays)],axis=1)
    assert table.notna().all().all()
    table.to_parquet(OUT/'matrix.parquet', compression='zstd', index=False)
    pd.DataFrame(records).to_csv(OUT/'libraries.tsv',sep='\t',index=False)
    stamp('verified',len(prior)*len(prior.columns),'core count comparisons, plus',
          len(libs)*19*2,'direct interval checks.',len(table),'sites and',len(libs),'libraries.')
    stamp('matrix digest',sha(OUT/'matrix.parquet'))


if __name__ == '__main__':
    main()
