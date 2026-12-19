# research/reviews/opus_audit/astra_timing/verify/code/vcount.py
"""Verifier recount (written without reusing the auditor's count.py) of H3K27ac fragment midpoints.

Sites
  frank   : clean & distal Frank et al. centers with ac_class Early or Late (anchors.parquet)
  history : every site carrying a non-zero all_measured weight in history_weights.parquet
            (chrom/center taken directly from the weight table, not from the auditor's site table)
Libraries: Astra's H3K27ac{Early,Late}_libraries.tsv; parquet paths as in Astra's recount.py
Filter 'unique': MAPQ >= 30, then one fragment per (chromosome, left, span), implemented with
np.unique on an int64 key (the auditor used pandas drop_duplicates).
Windows (midpoint = left + (span-1)//2):
  core  |mid - center| <= 500
  far   2000 < |mid - center| <= 10000 (both sides)
Output: verify/results/counts.parquet (one row per panel x site, one column per library x window)
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

RES = Path('/data2/codex/research/investigations')
RET = Path('/data2/codex/work/retained/fragments')
OUT = Path('/data2/codex/research/reviews/opus_audit/astra_timing/verify/results')


def log(*a):
    print(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), *a, flush=True)


def libraries():
    rows = []
    for tag in ['H3K27acEarly', 'H3K27acLate']:
        m = pd.read_csv(RES / f'fragments/results/{tag}_libraries.tsv', sep='\t')
        for r in m.itertuples():
            p = RET / 'original' / f'{r.public_name}.parquet' if tag.endswith('Early') else RET / f'{r.run_accession}.parquet'
            rows.append(dict(sample=r.public_name, stage='P12' if tag.endswith('Early') else 'adult', gt=r.gt,
                             collection=r.collection_date, path=str(p)))
    d = pd.DataFrame(rows)
    assert len(d) == 18
    return d


def sites():
    f = pd.read_parquet('/data2/codex/work/retained/development/frank/anchors.parquet',
                        columns=['chrom', 'center', 'clean', 'distal', 'ac_class'])
    f = f[f.clean & f.distal & f.ac_class.isin(['Early', 'Late'])]
    a = pd.DataFrame(dict(panel='frank', chrom=f.chrom.to_numpy(), center=f.center.to_numpy(), label=f.ac_class.to_numpy()))
    h = pd.read_parquet(RES / 'nuclear/results/history_weights.parquet')
    h = h[h.model.eq('all_measured')]
    h = h[(h.w_high > 0) | (h.w_low > 0)]
    b = h[['chrom', 'center']].drop_duplicates().assign(panel='history', label='weighted')
    s = pd.concat([a, b], ignore_index=True)
    log('sites', s.groupby(['panel', 'label']).size().to_dict())
    return s


def count(path, s):
    t = pq.read_table(path, columns=['ch', 'left', 'span', 'mapq'], use_threads=False).to_pandas()
    core = np.zeros(len(s), np.int64)
    far = np.zeros(len(s), np.int64)
    total = 0
    for i in range(1, 20):
        z = t[t.ch.to_numpy() == i]
        z = z[z.mapq.to_numpy() >= 30]
        key = np.unique((z.left.to_numpy().astype(np.int64) << 16) | z.span.to_numpy().astype(np.int64))
        left = key >> 16
        span = key & 0xFFFF
        mid = np.sort(left + (span - 1) // 2)
        total += len(mid)
        ix = np.flatnonzero(s.chrom.to_numpy() == f'chr{i}')
        c = s.center.to_numpy()[ix].astype(np.int64)
        f = lambda lo, hi: np.searchsorted(mid, hi, 'right') - np.searchsorted(mid, lo, 'left')  # inclusive [lo, hi]
        core[ix] = f(c - 500, c + 500)
        far[ix] = f(c - 10000, c - 2001) + f(c + 2001, c + 10000)
    return core, far, total


def main():
    log('start')
    libs = libraries()
    s = sites()
    cols = {}
    tot = {}
    for r in libs.itertuples():
        core, far, total = count(r.path, s)
        cols[f'{r.sample}|core'] = core
        cols[f'{r.sample}|far'] = far
        tot[r.sample] = total
        log(r.sample, 'unique total', total)
    out = pd.concat([s.reset_index(drop=True), pd.DataFrame(cols)], axis=1)
    out.to_parquet(OUT / 'counts.parquet', index=False)
    libs['total_unique'] = libs['sample'].map(tot)
    libs.drop(columns='path').to_csv(OUT / 'libraries.tsv', sep='\t', index=False)
    log('wrote', OUT)


if __name__ == '__main__':
    main()
