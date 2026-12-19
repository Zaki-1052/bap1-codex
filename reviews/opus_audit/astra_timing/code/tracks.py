# research/reviews/opus_audit/astra_timing/code/tracks.py
"""Recompute the track-based numbers (+0.352 P12, -0.508 adult, history -0.490) from the lab's
normalized H3K27ac bigWigs, at the same sites, with ratio-of-means and mean-of-logs estimators.

Window: [center-500, center+501) (1,001 bp), mean signal over all bases, uncovered bases = 0.
Track identities: research/manifests/chromatin_tracks.tsv (primary ac tracks) joined to the public
library names by Astra's fingerprint mapping (investigations/fragments/results/H3K27ac*_mapping.tsv).
Usage: python tracks.py COUNTDIR OUTDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

sys.path.insert(0, str(Path(__file__).parent))
from estimate import effects, history_weights, frank_groups, log  # noqa: E402

R = Path('/data2/codex/research')


def window_means(path, chrom, center):
    bw = pyBigWig.open(str(path))
    out = np.empty(len(center))
    for i, (c, x) in enumerate(zip(chrom, center)):
        v = bw.values(c, int(x) - 500, int(x) + 501, numpy=True)
        out[i] = np.nan_to_num(v, nan=0.0).mean()
    bw.close()
    return out


def main(countdir, outdir):
    countdir, outdir = Path(countdir), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    libs = pd.read_csv(countdir / 'libraries.tsv', sep='\t')
    c = pd.read_csv(countdir / 'counts_unique.tsv.gz', sep='\t', usecols=['panel', 'source_index', 'chrom', 'center', 'label'])
    tracks = pd.read_csv(R / 'manifests/chromatin_tracks.tsv', sep='\t')
    mp = pd.concat([pd.read_csv(R / f'investigations/fragments/results/H3K27ac{t}_mapping.tsv', sep='\t')
                    for t in ['Early', 'Late']])
    tracks = tracks[tracks.mark.eq('ac') & tracks.role.eq('primary')]
    mp = mp.merge(tracks[['track', 'path']], on='track', validate='one_to_one')
    assert len(mp) == 18
    libs = libs.merge(mp[['sample', 'track', 'path']], on='sample', validate='one_to_one')
    cache = outdir / 'track_window_means.tsv.gz'
    if cache.exists():
        m = pd.read_csv(cache, sep='\t')
        sig = m[libs['sample']].to_numpy()
    else:
        sig = np.column_stack([window_means(p, c.chrom.to_numpy(), c.center.to_numpy()) for p in libs.path])
        pd.concat([c, pd.DataFrame(sig, columns=libs['sample'])], axis=1).to_csv(cache, sep='\t', index=False, float_format='%.6g')
        log('track means written')
    a, b, ia, ib = frank_groups(c)
    specs = {'frank_late_early': [(a, b)]}
    for model in ['all_measured', 'raw']:
        w = history_weights(c, model)
        specs[f'history_{model}_Frank_minus_Zhao'] = [w['Frank'], w['Zhao']]
    rows = []
    for name, pairs in specs.items():
        for est, f in [('RoM', lambda s, x, y: np.log2((x @ s) / (y @ s))),
                       ('MoL_p0.25', lambda s, x, y: x @ np.log2(s + .25) - y @ np.log2(s + .25)),
                       ('MoL_p1', lambda s, x, y: x @ np.log2(s + 1) - y @ np.log2(s + 1))]:
            v = f(sig, *pairs[0])
            if len(pairs) == 2:
                v = v - f(sig, *pairs[1])
            for (adj, k), r in effects(v, libs).items():
                rows.append(dict(source='lab_bigwig', analysis=name, estimator=est, adjust=adj, term=k, **r))
    out = pd.DataFrame(rows)
    out.to_csv(outdir / 'track_effects.tsv', sep='\t', index=False, float_format='%.6g')
    print(out.pivot_table(index=['analysis', 'estimator'], columns=['adjust', 'term'], values='delta').round(3).to_string())
    libs.drop(columns=['path']).to_csv(outdir / 'track_libraries.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
