# research/reviews/opus_audit/astra_timing/code/background.py
"""Competing explanation: does a genome-wide loss of enrichment (more background) in mutant
libraries produce the sign-reversing late/early genotype effect?

The late/early log ratio is negative at P12 (early sites stronger) and positive in adults. Adding
uniform background to every site pulls any log ratio toward zero, so a mutant library with lower
signal-to-background would show +ve effect at P12 and -ve effect in adults: the same pattern as the
claim. This script recounts unique fragments (MAPQ>=30, deduplicated, as count.py) at all 111,795
Frank DHS centres in three windows: core |d|<=500, near flank 500<|d|<=2000, far flank
2000<|d|<=10000. It reports per library
  enrichment = mean core count / (far-flank count per bp * 1001) at all clean distal Frank sites,
and re-estimates the late/early contrast after subtracting each site's local far-flank background
(scaled to 1,001 bp): RoM_bgsub = log2(sum_late(core - bg) / sum_early(core - bg)).
Usage: python background.py COUNTDIR OUTDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from count import libraries, log, AUTO  # noqa: E402
from estimate import effects  # noqa: E402

RET = Path('/data2/codex/work/retained')


def main(countdir, outdir):
    countdir, outdir = Path(countdir), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    libs = libraries()
    order = pd.read_csv(countdir / 'libraries.tsv', sep='\t')['sample']
    assert list(libs['sample']) == list(order)
    f = pd.read_parquet(RET / 'development/frank/anchors.parquet', columns=['chrom', 'center', 'ac_class', 'clean', 'distal'])
    cache = outdir / 'frank_windows.npz'
    if cache.exists():
        z = np.load(cache)
        core, near, far = z['core'], z['near'], z['far']
    else:
        core = np.zeros((len(f), len(libs)), np.int32); near = core.copy(); far = core.copy()
        for j, r in enumerate(libs.itertuples()):
            fr = pd.read_parquet(r.path, columns=['ch', 'left', 'span', 'mapq'], use_threads=False)
            fr = fr[fr.mapq.to_numpy() >= 30].drop_duplicates(['ch', 'left', 'span'])
            for k, chrom in enumerate(AUTO, start=1):
                g = fr[fr.ch.to_numpy() == k]
                mid = np.sort(g.left.to_numpy(np.int64) + (g.span.to_numpy(np.int64) - 1) // 2)
                ix = np.flatnonzero(f.chrom.to_numpy() == chrom)
                c = f.center.to_numpy()[ix]

                def n(w):
                    return np.searchsorted(mid, c + w, side='right') - np.searchsorted(mid, c - w, side='left')
                n500, n2k, n10k = n(500), n(2000), n(10000)
                core[ix, j], near[ix, j], far[ix, j] = n500, n2k - n500, n10k - n2k
            log('windows', r.sample)
        np.savez_compressed(cache, core=core, near=near, far=far)
    far_bp = 2 * 8000  # 2000<|d|<=10000 on both sides
    bg = far / far_bp * 1001.0
    cd = (f.clean & f.distal).to_numpy()
    late = cd & f.ac_class.eq('Late').to_numpy()
    early = cd & f.ac_class.eq('Early').to_numpy()
    assert late.sum() == 5524 and early.sum() == 4986
    rows = []
    stats = {
        'enrichment_all_clean_distal': np.log2(core[cd].mean(0) / bg[cd].mean(0)),
        'enrichment_both_class': np.log2(core[cd & f.ac_class.eq('Both').to_numpy()].mean(0) / bg[cd & f.ac_class.eq('Both').to_numpy()].mean(0)),
        'RoM_core': np.log2(core[late].mean(0) / core[early].mean(0)),
        'RoM_far_flank': np.log2(far[late].mean(0) / far[early].mean(0)),
        'RoM_bgsub': np.log2((core[late] - bg[late]).sum(0) / len(np.flatnonzero(late)) / ((core[early] - bg[early]).sum(0) / len(np.flatnonzero(early)))),
        'RoM_local_enrichment': np.log2((core[late].mean(0) / bg[late].mean(0)) / (core[early].mean(0) / bg[early].mean(0))),
    }
    lib = pd.DataFrame(stats).assign(sample=libs['sample'].to_numpy(), stage=libs.stage.to_numpy(), gt=libs['gt'].to_numpy())
    lib.to_csv(outdir / 'background_library_values.tsv', sep='\t', index=False, float_format='%.6g')
    for name, v in stats.items():
        assert np.isfinite(v).all(), name
        for (adj, k), r in effects(v, libs).items():
            rows.append(dict(statistic=name, adjust=adj, term=k, **r))
    # Does adjusting for each library's enrichment remove the genotype effect? Within each age, regress the
    # RoM on genotype + collection + enrichment (one extra parameter; very few residual df).
    for stage in ['P12', 'adult']:
        m = libs.stage.eq(stage).to_numpy()
        y = stats['RoM_core'][m]
        X = np.column_stack([libs['gt'].eq('mut').to_numpy()[m].astype(float), stats['enrichment_all_clean_distal'][m]] +
                            [(libs.collection.to_numpy()[m] == c).astype(float) for c in sorted(set(libs.collection[m]))])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        df = m.sum() - np.linalg.matrix_rank(X)
        res = y - X @ beta
        se = np.sqrt(res @ res / df * np.linalg.pinv(X.T @ X)[0, 0]) if df > 0 else np.nan
        rows.append(dict(statistic='RoM_core_adjusted_for_enrichment', adjust='collection+enrichment', term=stage,
                         delta=beta[0], se=se, df=df, lo=np.nan, hi=np.nan, enrichment_coef=beta[1]))
    out = pd.DataFrame(rows)
    out.to_csv(outdir / 'background_effects.tsv', sep='\t', index=False, float_format='%.6g')
    print(lib.round(3).to_string(index=False))
    print(out[out.adjust != 'unadjusted'].round(3).to_string(index=False))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
