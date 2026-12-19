# research/reviews/opus_audit/astra_timing/code/groups.py
"""Check the group definitions behind the two audited contrasts and their sensitivity.

1. Frank et al. Early/Late classes: re-derive from the per-replicate H3K27ac peak-overlap columns of
   the Frank anchor table (Early = a P7 peak over the center in both P7 replicates and in neither P60
   replicate; Late = the reverse) and the clean + distal filters.
2. History groups: re-derive the d8-decile strata (mid_bin) and the conditional top/bottom-fifth
   rankings (Frank given Zhao decile within mid_bin, and Zhao given Frank) from
   normal_lineage_scores.tsv.gz; compare with normal_lineage_groups.parquet and with the support of
   the 'raw' weights in history_weights.parquet.
3. Sensitivity of the unweighted ('raw') fragment contrast to the pseudocounts in the two normal
   scores (Zhao: log2((d14+p)/(d4+p)), p in .01,.05,.25; Frank: Astra's pc05/pc10/pc25 columns) and
   to the number of strata. Only the raw model can be re-derived here; the overlap weights of the
   'all_measured' model are taken as given.
Usage: python groups.py COUNTDIR OUTDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from estimate import effects, log  # noqa: E402

RES = Path('/data2/codex/research/investigations')
RET = Path('/data2/codex/work/retained')


def tails(x, strata):
    y = x.groupby(strata).rank(method='average', pct=True)
    return np.select([y.gt(.8), y.le(.2)], [1, -1], 0)


def conditional(d, target, given, nbin=10):
    z = d[given].groupby(d.mid_bin).rank(method='average', pct=True)
    strata = d.mid_bin * nbin + np.minimum(nbin - 1, (z * nbin).astype(int))
    return tails(d[target], strata)


def main(countdir, outdir):
    countdir, outdir = Path(countdir), Path(outdir)
    rows = []
    # 1. Frank classes
    f = pd.read_parquet(RET / 'development/frank/anchors.parquet')
    p7 = (f.ac_P7_r1 > 0).astype(int) + (f.ac_P7_r2 > 0)
    p60 = (f.ac_P60_r1 > 0).astype(int) + (f.ac_P60_r2 > 0)
    early = (p7 == 2) & (p60 == 0)
    late = (p7 == 0) & (p60 == 2)
    distal = (f.tss_dist > 2000) & ~f.cgi
    rows += [dict(check='frank_early_rederived_equals_ac_class', value=bool((early == f.ac_class.eq('Early')).all())),
             dict(check='frank_late_rederived_equals_ac_class', value=bool((late == f.ac_class.eq('Late')).all())),
             dict(check='frank_distal_equals_tss_gt2kb_and_not_cgi', value=bool((distal == f.distal).all())),
             dict(check='frank_early_clean_distal_n', value=int((early & f.clean & f.distal).sum())),
             dict(check='frank_late_clean_distal_n', value=int((late & f.clean & f.distal).sum())),
             dict(check='frank_early_any_replicate_P7_only_n', value=int(((p7 >= 1) & (p60 == 0) & f.clean & f.distal).sum())),
             dict(check='frank_late_any_replicate_P60_only_n', value=int(((p60 >= 1) & (p7 == 0) & f.clean & f.distal).sum()))]
    # 2. History groups
    d = pd.read_csv(RES / 'nuclear/results/normal_lineage_scores.tsv.gz', sep='\t')
    dec = pd.qcut(d.d8, 10, labels=False)
    rows.append(dict(check='mid_bin_equals_d8_decile', value=float((dec.to_numpy() == d.mid_bin.to_numpy()).mean())))
    key = pd.read_parquet(RES / 'nuclear/results/normal_lineage_groups.parquet')
    h = pd.read_parquet(RES / 'nuclear/results/history_weights.parquet')
    for target, given in [('Frank', 'Zhao'), ('Zhao', 'Frank')]:
        mine = conditional(d, target, given)
        ref = key[(key.rule == 'given_' + given) & (key.reference == target)]
        assert np.array_equal(ref.source_index.to_numpy(), d.source_index.to_numpy())
        rows.append(dict(check=f'{target}_given_{given}_groups_identical', value=bool(np.array_equal(mine, ref.value.to_numpy()))))
        rows.append(dict(check=f'{target}_given_{given}_n_high', value=int((mine == 1).sum())))
        rows.append(dict(check=f'{target}_given_{given}_n_low', value=int((mine == -1).sum())))
        raw = h[(h.target == target) & (h.model == 'raw')].set_index('source_index')
        sel = d.source_index[mine != 0]
        rows.append(dict(check=f'{target}_raw_weight_support_matches', value=bool(
            set(raw.index[raw.w_high > 0]) == set(d.source_index[mine == 1]) and set(raw.index[raw.w_low > 0]) == set(d.source_index[mine == -1])
            and set(raw.index) == set(sel))))
        am = h[(h.target == target) & (h.model == 'all_measured')]
        rows.append(dict(check=f'{target}_all_measured_same_sites_as_raw', value=bool(set(am.source_index) == set(raw.index))))
        rows.append(dict(check=f'{target}_all_measured_ess_high', value=float(1 / (am.w_high ** 2).sum())))
        rows.append(dict(check=f'{target}_all_measured_ess_low', value=float(1 / (am.w_low ** 2).sum())))
    pd.DataFrame(rows).to_csv(outdir / 'group_checks.tsv', sep='\t', index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    # 3. Pseudocount and strata sensitivity of the raw contrast (fragment RoM, unique fragments)
    libs = pd.read_csv(countdir / 'libraries.tsv', sep='\t')
    c = pd.read_csv(countdir / 'counts_unique.tsv.gz', sep='\t')
    lin = c[c.panel.eq('lineage')].set_index('source_index').loc[d.source_index]
    n = lin[libs['sample']].to_numpy(dtype=float)
    out = []
    base = {}
    for zp in [.01, .05, .25]:
        d['Zhao_alt'] = np.log2((d.d14 + zp) / (d.d4 + zp))
        for fcol in ['Frank_pc05', 'Frank', 'Frank_pc25']:
            for nbin in [5, 10, 20]:
                vals = []
                groups = {}
                for target, given in [('Frank', 'Zhao'), ('Zhao', 'Frank')]:
                    dd = d.assign(Frank=d[fcol], Zhao=d.Zhao_alt)
                    g = conditional(dd, target, given, nbin)
                    groups[target] = g
                    hi, lo = g == 1, g == -1
                    vals.append(np.log2(n[hi].mean(0) / n[lo].mean(0)))
                v = vals[0] - vals[1]
                e = effects(v, libs)
                tag = (zp, fcol, nbin)
                if tag == (.05, 'Frank', 10):
                    base = groups
                agree = {t: float(np.mean(groups[t][base[t] != 0] == base[t][base[t] != 0])) if base else np.nan for t in groups}
                for k in ['P12', 'adult', 'interaction']:
                    r = e[('collection', k)]
                    out.append(dict(zhao_pseudocount=zp, frank_score=fcol, n_strata_given=nbin, term=k, delta=r['delta'],
                                    lo=r['lo'], hi=r['hi'], n_frank_high=int((groups['Frank'] == 1).sum()),
                                    n_zhao_high=int((groups['Zhao'] == 1).sum())))
    o = pd.DataFrame(out)
    # Membership agreement with the primary definition
    agree_rows = []
    for zp in [.01, .05, .25]:
        for fcol in ['Frank_pc05', 'Frank', 'Frank_pc25']:
            for nbin in [5, 10, 20]:
                dd = d.assign(Frank=d[fcol], Zhao=np.log2((d.d14 + zp) / (d.d4 + zp)))
                for target, given in [('Frank', 'Zhao'), ('Zhao', 'Frank')]:
                    g = conditional(dd, target, given, nbin)
                    b = base[target]
                    agree_rows.append(dict(zhao_pseudocount=zp, frank_score=fcol, n_strata_given=nbin, target=target,
                                           frac_primary_high_still_high=float(np.mean(g[b == 1] == 1)),
                                           frac_primary_low_still_low=float(np.mean(g[b == -1] == -1))))
    o = o.merge(pd.DataFrame(agree_rows).pivot_table(index=['zhao_pseudocount', 'frank_score', 'n_strata_given'],
                columns='target', values='frac_primary_high_still_high').add_prefix('high_retained_').reset_index(),
                on=['zhao_pseudocount', 'frank_score', 'n_strata_given'])
    o.to_csv(outdir / 'group_sensitivity_raw.tsv', sep='\t', index=False, float_format='%.6g')
    print(o[o.term == 'adult'].round(3).to_string(index=False))
    log('done groups')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
