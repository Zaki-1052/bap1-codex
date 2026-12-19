# investigations/polycomb/code/label_controls.py
"""Rank observed results under all sex- and date-preserving changes of assay labels."""
import argparse
from itertools import combinations, product
import warnings

import numpy as np
import pandas as pd

import age_interaction as age
import side_response as side
import fragment_quant as fq
from branches import PerfectSeparationWarning, weigh
from forecast import design_forecast
from helpers import R, TAB, fetch, read, write
from k36split import k36matrix
from regional_measures import matched

STAGES = ['P12', 'adult']


def alternatives(frame, keys):
    """Assign the same number of nominal mutants to a library stratum as in the original."""
    base = frame.condition.eq('mut').to_numpy()
    assert frame.condition.eq('ctrl').sum() == base.sum()
    assert np.array_equal(base, np.arange(len(base)) >= base.sum())
    choices = []
    for _, idx in frame.groupby(keys).indices.items():
        assert 2 * base[idx].sum() == len(idx)
        choices.append(list(combinations(idx, len(idx) // 2)))
    flags = []
    for each in product(*choices):
        status = np.zeros(len(frame), bool)
        status[np.concatenate(each)] = True
        flags.append(status)
    z = np.stack(flags)
    assert len(np.unique(z, axis=0)) == len(z)
    assert (z.sum(axis=1) == base.sum()).all()
    # Complementary labelings give equal and opposite assay changes.
    ordered = np.argsort((~z).sum(axis=1) + np.arange(len(z)) / len(z))
    np.testing.assert_array_equal(ordered, np.arange(len(z)))
    np.testing.assert_array_equal(z, ~z[::-1])
    labels = pd.DataFrame(dict(code=[''.join('M' if v else 'C' for v in row) for row in z],
                               retained_mutants=z[:, base].sum(axis=1), original=(z == base).all(axis=1)))
    assert labels.original.sum() == 1
    return labels, (2 * z.astype(int) - 1) / base.sum()


def panels():
    sheet = read(TAB / 'k36_metadata.tsv')
    x = sheet[sheet.mark.eq('H3K36me2')].sort_values(['condition', 'rep']).reset_index(drop=True)
    assert x.track.tolist() == side.K36_ALL
    direct = read(R / 'investigations/cohorts/results/k36_to_pools.tsv').set_index('track').loc[x.track]
    np.testing.assert_array_equal(direct.tag, x.tag)
    np.testing.assert_array_equal(direct.sex, x.sex)
    np.testing.assert_array_equal(direct.condition, x.condition)
    birth = pd.to_datetime(direct.dob).dt.strftime('%y%m%d').astype(int)
    np.testing.assert_array_equal(birth, x.birth_YYMMDD)
    h36 = alternatives(x, ['sex', 'birth_YYMMDD'])
    assert len(h36[0]) == 240
    listing = [pd.DataFrame(dict(mark='K36', key=x.track, tag=x.tag, condition=x.condition, sex=x.sex,
                                 stratum=x.birth_YYMMDD.astype(str), order=np.arange(len(x))))]
    h27 = {}
    for stage, file in zip(STAGES, ['raw_early_samples.tsv', 'public_me3.tsv'], strict=True):
        y = read(TAB / file).sort_values(['condition', 'rep']).reset_index(drop=True)
        names = age.ordered_tracks(stage)
        assert y.rep.tolist() == [1, 2, 3, 4] * 2
        assert len(names) == len(y)
        h27[stage] = alternatives(y, ['sex', 'collection_date'])
        assert len(h27[stage][0]) == 24
        listing.append(pd.DataFrame(dict(mark='K27_' + stage, key=names, tag=y.label, condition=y.condition,
           sex=y.sex, stratum=y.collection_date, order=np.arange(len(y)))))
    write(pd.concat(listing, ignore_index=True), TAB / 'label_libraries.tsv')
    return h36, h27


def center_weights(d, m, index):
    # Unlike the split study, every available K36 library determines rank.
    # The pooled mean is invariant under changes of labels. No K36me3 is used.
    design = design_forecast(d, 'loc', 'k36me2_d')
    design = design[[k for k in design if 'e_me3' not in k]].copy()
    design['pooled'] = m.mean(axis=1)
    design['pooled_sq'] = design.pooled ** 2
    assert not any('me3' in col for col in design)
    for i, coeff in enumerate(index):
        score = m @ coeff
        left, right = np.quantile(score, [.25, .75])
        assert right > left
        use = (score >= right) | (score <= left)
        high = score[use] >= right
        with warnings.catch_warnings():
            warnings.simplefilter('error', PerfectSeparationWarning)
            h, l, diagnostics = weigh(high, design.loc[use])
        weights = np.zeros((len(d), 2))
        weights[use] = np.column_stack([h, l])
        yield i, weights, dict(selected=use.sum(), side1=high.sum(), side2=(~high).sum(),
                   ess_upper=1 / (h @ h), ess_lower=1 / (l @ l),
                   max_smd=diagnostics.weighted_smd.abs().max(), separation=(h - l) @ score[use])


def side_weights(d, r, m, index):
    matrix = np.log2(m[:, 1] + 1.) - np.log2(m[:, 0] + 1.)
    assert matrix.shape == (len(d), 12)
    baseline = matrix.mean(axis=1)
    for i, coeff in enumerate(index):
        score = matrix @ coeff
        # The same vector is provided in the unused 'verify' field, which is deliberately omitted.
        w, audit = side.assign(d, r, 'pooled', [(i, score, baseline, score)], 'local')
        assert w is not None and audit[0]['supported']
        row = audit[0]
        yield i, w, dict(selected=row['used'], side1=row['right'], side2=row['used'] - row['right'],
                   ess_upper=row['ess_right'], ess_lower=row['ess_left'],
                   max_smd=row['max_abs_smd'], separation=row['score'])


def central_signals(d, source):
    panels = {}
    for stage, which in zip(STAGES, ['early', 'adult'], strict=True):
        if source == 'plot':
            keys = age.ordered_tracks(stage)
            table = fetch('ub', 'local', columns=['row', *keys]).set_index('row').loc[d.row]
            m = table[keys].to_numpy(dtype=float)
            expected = d.e_me3_d if which == 'early' else d.me3_d
            np.testing.assert_allclose(np.diff(np.log2(1 + m).reshape(-1, 2, 4).mean(axis=2)).ravel(),
                                       expected, atol=1.e-6)
        else:
            s, tab = fq.matrix(which, mode=source, window='local')
            s = s.sort_values(['condition', 'rep']).reset_index(drop=True)
            m = tab.loc[d.landmark, s.key].to_numpy(dtype=float)
            m *= 1.e6 / s.depth.to_numpy()[None, :]
        assert m.shape == (len(d), 8)
        panels[stage] = m
    return panels


def side_signals(d, region, raw, source):
    panels = {}
    for stage, label in zip(STAGES, ['early', 'adult'], strict=True):
        if source == 'plot':
            cols = [side.grid.LAB.index(k) for k in age.ordered_tracks(stage)]
            pair = [raw[region, loc][:, cols] for loc in ['left', 'right']]
        else:
            s = read(TAB / f'side_{label}_depth.tsv')
            y = read(TAB / f'side_{label}_counts.tsv.gz')
            assert y.landmark.equals(d.landmark)
            s = s.sort_values(['condition', 'rep']).reset_index(drop=True)
            pair = []
            for loc in ['left', 'right']:
                columns = [f'{source}_{region}_{loc}_{k}' for k in s.key]
                pair.append(y[columns].to_numpy(dtype=float) * 1.e6 / s[source].to_numpy()[None, :])
        assert pair[0].shape == pair[1].shape == (len(d), 8)
        panels[stage] = pair
    return panels


def evaluate(name, source, d, iterator, panels, h36, h27, kind):
    result = []
    allocation = []
    observed = []
    weights = []
    for i, w, support in iterator:
        info = h36[0].iloc[i].to_dict()
        vectors = {}
        for stage in STAGES:
            if kind == 'center':
                h, l = w.T @ panels[stage]
            else:
                left, right = panels[stage]
                h, l, _, _ = side.actual(w, left, right, 1.)
            assert min(h.min(), l.min()) > 0
            vectors[stage] = np.log2(h / l)
        key = dict(region=name, scale=source, scope=kind)
        early, adult = [v[4:].mean() - v[:4].mean() for v in vectors.values()]
        result.append(dict(**key, **info, n_sites=len(d), **support,
                           P12=early, adult=adult, interaction=adult - early))
        if info['original']:
            specific = age.estimate(list(vectors.values()))
            np.testing.assert_allclose([specific['early'], specific['adult']], [early, adult])
            observed.append(dict(**key, **specific))
            weights.append(pd.DataFrame(w, columns=['first', 'second']).assign(**key, landmark=d.landmark))
            for stage, values in vectors.items():
                labels, index = h27[stage]
                out = index @ values
                np.testing.assert_allclose(out[labels.original], early if stage == 'P12' else adult)
                allocation.append(labels.assign(**key, stage=stage, estimate=out))
        if (i + 1) % 60 == 0:
            print(name, i + 1, 'labelings', flush=True)
    table = pd.DataFrame(result)
    assert len(table) == len(h36[0]) and len(observed) == len(weights) == 1
    for field in ['P12', 'adult', 'interaction']:
        x = table[field].to_numpy()
        np.testing.assert_allclose(x, -x[::-1], atol=1e-6)
    return table, pd.concat(allocation), pd.DataFrame(observed), weights[0]


def summarize(results, target, variable, keys):
    lines = []
    for label, u in results.groupby(keys):
        values = u[variable].to_numpy()
        observed = u.loc[u.original, variable].item()
        midpoint = u.retained_mutants.max() / 2
        other = u.loc[u.retained_mutants.eq(midpoint), variable].to_numpy()
        assert len(other) > 0 and np.isfinite(values).all()
        lines.append(dict(**dict(zip(keys, label, strict=True)), reassigned=target, quantity=variable,
                      observed=observed, n=len(values), le=(values <= observed + 1e-8).sum(),
                      ge=(values >= observed - 1e-8).sum(), n_balanced=len(other),
                      min_balanced=other.min(), max_balanced=other.max(),
                      q025_balanced=np.quantile(other, .025), q975_balanced=np.quantile(other, .975)))
    return pd.DataFrame(lines)


def run(source):
    h36, h27 = panels()
    d = age.broader()
    m = k36matrix(d, 'k36me2', add4=True).reshape(len(d), 12)
    outputs = [evaluate('center', source, d, center_weights(d, m, h36[1]), central_signals(d, source),
                        h36, h27, 'center')]
    x, raw, marks = side.prepare(matched('primary'))
    assert len(x) == 4437
    for region in side.REGIONS:
        fit = side_weights(x, region, marks[region], h36[1])
        outputs.append(evaluate(region, source, x, fit, side_signals(x, region, raw, source),
                                h36, h27, 'paired_sides'))
    tables = {}
    for tag, values in zip(['K36', 'K27', 'observed', 'weights'], zip(*outputs), strict=True):
        y = pd.concat(values, ignore_index=True)
        ext = '.tsv.gz' if tag == 'weights' else '.tsv'
        write(y, TAB / f'label_{source}_{tag}{ext}')
        tables[tag] = y
    keys = ['region', 'scale', 'scope']
    notes = [summarize(tables['K36'], 'K36', label, keys) for label in ['P12', 'adult', 'interaction']]
    notes.append(summarize(tables['K27'], 'K27', 'estimate', keys + ['stage']))
    result = pd.concat(notes, ignore_index=True)
    write(result, TAB / f'label_{source}_summary.tsv')
    print(result.round(4).to_string(index=False), flush=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('source', choices=['plot', 'map30'])
    run(cli.parse_args().source)
