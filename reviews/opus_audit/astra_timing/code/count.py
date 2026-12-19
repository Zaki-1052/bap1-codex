# research/reviews/opus_audit/astra_timing/code/count.py
"""Independent recount of H3K27ac fragment midpoints at the two Astra site panels.

Panels (positions taken from Astra's retained anchor tables, groups re-derived in groups.py):
  frank   : 10,510 clean distal Frank et al. DHS centers, ac_class Early (4,986) or Late (5,524)
  lineage : 36,419 Sarropoulos atlas centers with Zhao d8 >= 0.15 (normal_lineage_scores.tsv.gz)

Libraries: 8 P12 H3K27ac (Astra pairs.cpp extraction of the lab BAMs) and 10 adult H3K27ac
(Astra realignment of PRJNA1418631 FASTQs to the lab mm10 index). Parquet hashes are checked
against Astra's JSON records before use.

Counting convention (written independently of Astra's recount.py): a fragment is counted once at
midpoint left + (span - 1) // 2 (0-based, leftmost central base for even spans) if the midpoint lies
in [center - 500, center + 500] (1,001 bp).
Filters: 'all'    every proper autosomal pair in the parquet
         'unique' pair MAPQ >= 30, then one fragment per (chromosome, left, span)

Also writes total fragment counts per library and filter (library sizes for CPM scaling).
Usage: python count.py OUTDIR
"""
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa

pa.set_cpu_count(2)
pa.set_io_thread_count(1)

RES = Path('/data2/codex/research/investigations')
RET = Path('/data2/codex/work/retained')
FRES = RES / 'fragments/results'
HALF = 500
AUTO = [f'chr{i}' for i in range(1, 20)]


def log(*a):
    print(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), *a, flush=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def libraries():
    rows = []
    for tag, stage in [('H3K27acEarly', 'P12'), ('H3K27acLate', 'adult')]:
        m = pd.read_csv(FRES / f'{tag}_libraries.tsv', sep='\t')
        for r in m.itertuples():
            if stage == 'P12':
                path = RET / 'fragments/original' / f'{r.public_name}.parquet'
                record = FRES / f'{r.public_name}_bam.json'
            else:
                path = RET / 'fragments' / f'{r.run_accession}.parquet'
                record = FRES / f'{r.run_accession}_complete.json'
            rows.append(dict(sample=r.public_name, run=r.run_accession, stage=stage, gt=r.gt,
                             collection=r.collection_date, sex=r.sex, path=str(path), record=str(record)))
    d = pd.DataFrame(rows)
    assert len(d) == 18 and d['sample'].is_unique
    n = d.groupby(['stage', 'gt']).size().to_dict()
    assert n == {('P12', 'ctrl'): 4, ('P12', 'mut'): 4, ('adult', 'ctrl'): 5, ('adult', 'mut'): 5}, n
    return d


def sites():
    f = pd.read_parquet(RET / 'development/frank/anchors.parquet')
    keep = f.clean & f.distal & f.ac_class.isin(['Early', 'Late'])
    a = f.loc[keep, ['chrom', 'center', 'ac_class']].copy()
    a['panel'] = 'frank'
    a['source_index'] = np.flatnonzero(keep.to_numpy())
    a = a.rename(columns={'ac_class': 'label'})
    s = pd.read_csv(RES / 'nuclear/results/normal_lineage_scores.tsv.gz', sep='\t',
                    usecols=['chrom', 'center', 'source_index'])
    x = pd.read_parquet(RET / 'lineage/loci/anchors.parquet', columns=['chrom', 'center'])
    # The history weights refer to the lineage anchor table by row number.
    assert np.array_equal(x.chrom.to_numpy()[s.source_index], s.chrom.to_numpy())
    assert np.array_equal(x.center.to_numpy()[s.source_index], s.center.to_numpy())
    b = s.assign(panel='lineage', label='atlas')
    out = pd.concat([a[['panel', 'source_index', 'chrom', 'center', 'label']],
                     b[['panel', 'source_index', 'chrom', 'center', 'label']]], ignore_index=True)
    assert out.chrom.isin(AUTO).all()
    assert (out.panel.eq('frank') & out.label.eq('Early')).sum() == 4986
    assert (out.panel.eq('frank') & out.label.eq('Late')).sum() == 5524
    assert out.panel.eq('lineage').sum() == 36419
    return out


def count_library(path, s):
    z = pd.read_parquet(path, columns=['ch', 'left', 'span', 'mapq'], use_threads=False)
    assert z.ch.between(1, 19).all()
    counts = {k: np.zeros(len(s), dtype=np.int32) for k in ['all', 'unique']}
    totals = {'all': 0, 'unique': 0}
    for j, chrom in enumerate(AUTO, start=1):
        fr = z[z.ch.to_numpy() == j]
        left = fr.left.to_numpy(np.int64)
        span = fr.span.to_numpy(np.int64)
        mid_all = left + (span - 1) // 2
        q = fr.mapq.to_numpy() >= 30
        u = pd.DataFrame({'left': left[q], 'span': span[q]}).drop_duplicates()
        mid_u = u.left.to_numpy() + (u.span.to_numpy() - 1) // 2
        totals['all'] += len(mid_all)
        totals['unique'] += len(mid_u)
        ix = np.flatnonzero(s.chrom.to_numpy() == chrom)
        c = s.center.to_numpy()[ix]
        for key, mids in [('all', np.sort(mid_all)), ('unique', np.sort(mid_u))]:
            counts[key][ix] = np.searchsorted(mids, c + HALF, side='right') - np.searchsorted(mids, c - HALF, side='left')
    return counts, totals


def main(outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    libs = libraries()
    s = sites()
    mats = {k: np.zeros((len(s), len(libs)), dtype=np.int32) for k in ['all', 'unique']}
    tot = []
    for j, r in enumerate(libs.itertuples()):
        rec = json.loads(Path(r.record).read_text())
        digest = sha256(r.path)
        assert digest == rec['sha256'], (r.sample, 'hash mismatch')
        c, t = count_library(r.path, s)
        assert t['all'] == rec['autosomes'], (r.sample, t['all'], rec['autosomes'])
        for k in mats:
            mats[k][:, j] = c[k]
        tot.append(dict(sample=r.sample, total_all=t['all'], total_unique=t['unique'], sha256=digest))
        log(r.sample, t, 'frank sites late-mean', round(c['unique'][(s.label == 'Late').to_numpy()].mean(), 3))
    libs = libs.merge(pd.DataFrame(tot), on='sample', validate='one_to_one')
    libs.drop(columns=['path', 'record']).to_csv(outdir / 'libraries.tsv', sep='\t', index=False)
    for k, m in mats.items():
        df = pd.concat([s.reset_index(drop=True), pd.DataFrame(m, columns=libs['sample'])], axis=1)
        df.to_csv(outdir / f'counts_{k}.tsv.gz', sep='\t', index=False)
    log('wrote', outdir)


if __name__ == '__main__':
    main(sys.argv[1])
