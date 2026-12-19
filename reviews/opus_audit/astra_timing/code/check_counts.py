# research/reviews/opus_audit/astra_timing/code/check_counts.py
"""Compare the independent recount (count.py) with Astra's retained per-site counts
(work/retained/fragments/counts/<sample>.parquet, columns proper_500 and unique_500)
at every site of both panels, and the P12 counts with a second extraction of the same lab BAMs
(Opus bam_fragments.py: read-1 records with TLEN>0, i.e. one orientation class of pairs,
MAPQ of read 1 instead of the pair minimum). Usage: python check_counts.py COUNTDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RET = Path('/data2/codex/work/retained')
AUTO = [f'chr{i}' for i in range(1, 20)]


def main(d):
    d = Path(d)
    libs = pd.read_csv(d / 'libraries.tsv', sep='\t')
    mine = {k: pd.read_csv(d / f'counts_{k}.tsv.gz', sep='\t') for k in ['all', 'unique']}
    s = mine['all'][['panel', 'source_index', 'chrom', 'center']]
    rows = []
    for r in libs.itertuples():
        a = pd.read_parquet(RET / 'fragments/counts' / f'{r.sample}.parquet',
                            columns=['chrom', 'center', 'source', 'i', 'proper_500', 'unique_500'])
        a = a[a.source.isin(['frank', 'lineage'])].set_index(['source', 'i'])
        b = a.loc[list(zip(s.panel, s.source_index))]
        assert np.array_equal(b.center.to_numpy(), s.center.to_numpy())
        for mk, ak in [('all', 'proper_500'), ('unique', 'unique_500')]:
            x = mine[mk][r.sample].to_numpy()
            y = b[ak].to_numpy()
            rows.append(dict(sample=r.sample, filter=mk, n_sites=len(x), n_identical=int((x == y).sum()),
                             max_abs_diff=int(np.abs(x - y).max()), sum_mine=int(x.sum()), sum_astra=int(y.sum())))
    out = pd.DataFrame(rows)
    out.to_csv(d / 'check_vs_astra_counts.tsv', sep='\t', index=False)
    print(out.to_string(index=False))
    # Second extraction of P12 from the lab BAMs: compare late/early log ratio of means at Frank sites.
    rows = []
    f = s.panel.eq('frank').to_numpy()
    late = (mine['all'].label == 'Late').to_numpy() & f
    early = (mine['all'].label == 'Early').to_numpy() & f
    for r in libs[libs.stage.eq('P12')].itertuples():
        z = pd.read_parquet(RET / 'opus/fragments' / f'{r.sample}.parquet', columns=['ch', 'left', 'span', 'mapq'])
        cnt = np.zeros(len(s), dtype=np.int64)
        for j, chrom in enumerate(AUTO, start=1):
            fr = z[z.ch.to_numpy() == j]
            mid = np.sort(fr.left.to_numpy(np.int64) + (fr.span.to_numpy(np.int64) - 1) // 2)
            ix = np.flatnonzero(s.chrom.to_numpy() == chrom)
            c = s.center.to_numpy()[ix]
            cnt[ix] = np.searchsorted(mid, c + 500, side='right') - np.searchsorted(mid, c - 500, side='left')
        x = mine['all'][r.sample].to_numpy()
        rows.append(dict(sample=r.sample, pairs_half=len(z), late_early_log2_full=np.log2(x[late].mean() / x[early].mean()),
                         late_early_log2_half=np.log2(cnt[late].mean() / cnt[early].mean()),
                         frac_counted_half=cnt.sum() / x.sum(), site_spearman=pd.Series(x[f]).corr(pd.Series(cnt[f]), method='spearman')))
    h = pd.DataFrame(rows)
    h.to_csv(d / 'check_p12_second_extraction.tsv', sep='\t', index=False)
    print(h.round(4).to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1])
