# research/reviews/opus_audit/astra_timing/code/compression.py
"""Is the sign-reversing late/early genotype effect more than a constant fractional loss of separation?

In controls the late/early log ratio is negative at P12 and positive in adults. If mutants kept a
fixed fraction (1 - kappa) of the control separation at both ages, the genotype effect would be
+kappa*|ctrl| at P12 and -kappa*|ctrl| in adults, and the adult-minus-P12 interaction would be
-kappa*(|ctrl_P12| + |ctrl_adult|) without any age-specific process. This script estimates
kappa_age = 1 - mean(mut)/mean(ctrl) per age and estimator, the difference kappa_P12 - kappa_adult,
and the interaction predicted by each age's kappa, with a library bootstrap within age x genotype.
Usage: python compression.py RESULTSDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 7
B = 20000


def kappa(v, stage, gt):
    out = {}
    for s in ['P12', 'adult']:
        c = v[(stage == s) & (gt == 'ctrl')].mean()
        m = v[(stage == s) & (gt == 'mut')].mean()
        out[s] = (1 - m / c, c, m - c)
    return out


def main(res):
    res = Path(res)
    lv = pd.read_csv(res / 'estimates/library_values.tsv', sep='\t')
    lv = lv[(lv['filter'] == 'unique') & (lv.analysis == 'frank_late_early')]
    bgv = pd.read_csv(res / 'background/background_library_values.tsv', sep='\t')
    libs = pd.read_csv(res / 'counts/libraries.tsv', sep='\t')
    series = {e: lv[lv.estimator == e].set_index('sample').loc[libs['sample'], 'value'].to_numpy() for e in lv.estimator.unique()}
    b = bgv.set_index('sample').loc[libs['sample']]
    series['RoM_bgsub_far_flank'] = b.RoM_bgsub.to_numpy()
    series['RoM_local_enrichment'] = b.RoM_local_enrichment.to_numpy()
    stage, gt = libs.stage.to_numpy(), libs['gt'].to_numpy()
    cells = [np.flatnonzero((stage == s) & (gt == g)) for s in ['P12', 'adult'] for g in ['ctrl', 'mut']]
    rng = np.random.default_rng(SEED)
    rows = []
    for name, v in series.items():
        k = kappa(v, stage, gt)
        boot = np.empty((B, 2))
        for i in range(B):
            idx = np.concatenate([rng.choice(c, len(c)) for c in cells])
            kb = kappa(v[idx], stage[idx], gt[idx])
            boot[i] = [kb['P12'][0], kb['adult'][0]]
        d = boot[:, 0] - boot[:, 1]
        obs_inter = k['adult'][2] - k['P12'][2]
        sep = abs(k['P12'][1]) + abs(k['adult'][1])
        rows.append(dict(estimator=name, ctrl_P12=k['P12'][1], ctrl_adult=k['adult'][1],
                         effect_P12=k['P12'][2], effect_adult=k['adult'][2], observed_interaction=obs_inter,
                         kappa_P12=k['P12'][0], kappa_P12_lo=np.quantile(boot[:, 0], .025), kappa_P12_hi=np.quantile(boot[:, 0], .975),
                         kappa_adult=k['adult'][0], kappa_adult_lo=np.quantile(boot[:, 1], .025), kappa_adult_hi=np.quantile(boot[:, 1], .975),
                         kappa_diff=k['P12'][0] - k['adult'][0], kappa_diff_lo=np.quantile(d, .025), kappa_diff_hi=np.quantile(d, .975),
                         interaction_if_kappa_P12=-k['P12'][0] * sep, interaction_if_kappa_adult=-k['adult'][0] * sep,
                         interaction_if_common_kappa=-(k['P12'][0] + k['adult'][0]) / 2 * sep))
    out = pd.DataFrame(rows)
    out.to_csv(res / 'compression.tsv', sep='\t', index=False, float_format='%.6g')
    pd.set_option('display.width', 250)
    print(out.round(3).T.to_string())


if __name__ == '__main__':
    main(sys.argv[1])
