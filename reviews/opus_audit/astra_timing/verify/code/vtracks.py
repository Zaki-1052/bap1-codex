# research/reviews/opus_audit/astra_timing/verify/code/vtracks.py
"""Parquet-independent check of the Frank late/early contrast from the lab percentile-normalized
bigWigs (manifests/chromatin_tracks.tsv, mark ac, role primary; sample->track mapping from Astra's
fingerprint tables fragments/results/H3K27ac{Early,Late}_mapping.tsv).

Per site: mean of bigWig values over [c-500, c+500] with uncovered bases as 0 ('zero'), and pyBigWig
exact mean over covered bases only ('covered').
Per library: RoM = log2(mean_late / mean_early) over 5,524 Late and 4,986 Early clean distal sites.
Output: verify/results/track_sites.parquet, track_library_values.tsv
"""
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

R = Path('/data2/codex/research')
OUT = R / 'reviews/opus_audit/astra_timing/verify/results'


def log(*a):
    print(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), *a, flush=True)


def main():
    log('start')
    f = pd.read_parquet('/data2/codex/work/retained/development/frank/anchors.parquet',
                        columns=['chrom', 'center', 'clean', 'distal', 'ac_class'])
    f = f[f.clean & f.distal & f.ac_class.isin(['Early', 'Late'])].reset_index(drop=True)
    assert (f.ac_class == 'Early').sum() == 4986 and (f.ac_class == 'Late').sum() == 5524
    man = pd.read_csv(R / 'manifests/chromatin_tracks.tsv', sep='\t').set_index('track')
    maps = pd.concat([pd.read_csv(R / f'investigations/fragments/results/H3K27ac{t}_mapping.tsv', sep='\t',
                                  usecols=['sample', 'track']) for t in ['Early', 'Late']])
    site_cols, rows = {}, []
    for r in maps.itertuples():
        path = man.loc[r.track, 'path']
        bw = pyBigWig.open(path)
        z = np.empty(len(f)); cv = np.empty(len(f))
        for i, (c, x) in enumerate(zip(f.chrom, f.center)):
            v = bw.values(c, int(x) - 500, int(x) + 501, numpy=True)
            z[i] = np.nan_to_num(v, nan=0.0).mean()
            s = bw.stats(c, int(x) - 500, int(x) + 501, type='mean', exact=True)[0]
            cv[i] = 0.0 if s is None else s
        bw.close()
        late = (f.ac_class == 'Late').to_numpy()
        site_cols[f'{r.sample}|zero'] = z
        site_cols[f'{r.sample}|covered'] = cv
        rows.append(dict(sample=r.sample, track=r.track, path=path,
                         RoM_zero=np.log2(z[late].mean() / z[~late].mean()),
                         RoM_covered=np.log2(cv[late].mean() / cv[~late].mean())))
        log(r.sample, r.track, round(rows[-1]['RoM_zero'], 4))
    pd.concat([f[['chrom', 'center', 'ac_class']], pd.DataFrame(site_cols)], axis=1).to_parquet(OUT / 'track_sites.parquet', index=False)
    pd.DataFrame(rows).to_csv(OUT / 'track_library_values.tsv', sep='\t', index=False)
    log('done')


if __name__ == '__main__':
    main()
