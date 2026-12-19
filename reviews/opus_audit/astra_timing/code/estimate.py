# research/reviews/opus_audit/astra_timing/code/estimate.py
"""Estimator, single-library and resampling audit of Astra's development-timing H3K27ac contrasts.

Inputs: the per-site recount (count.py; identical to Astra's retained counts at all 844,722
site-library values) and, for the history contrast, Astra's overlap weights
(investigations/nuclear/results/history_weights.parquet).

Per-library statistics (all computed inside one library, so library depth cancels for RoM):
  RoM         log2( mean_late(n) / mean_early(n) )                      [Astra's estimator]
  MoL_p1      mean_late log2(n+1)   - mean_early log2(n+1)
  MoL_p0.5    mean_late log2(n+0.5) - mean_early log2(n+0.5)
  MoL_cpm0.1  same with log2(1e6 n / N + 0.1), N = library fragments after the same filter
  RoM_trim10  log2 of 10%-trimmed means (each tail of each group)
For weighted history groups the means become weighted sums with Astra's weights (sum to 1); the
trimmed variant is omitted there.

Genotype effect per age: OLS of the statistic on genotype + collection indicators (Astra's primary
'collection' adjustment), and unadjusted Welch. Interaction = adult effect - P12 effect, SE combined,
Welch-Satterthwaite df (as Astra's compare()).
Resampling: (A) libraries within age x genotype (unadjusted difference), (B) libraries within
collection x genotype (collection-adjusted OLS; single-library cells fixed), (C) sites within
groups holding libraries fixed, (D) leave-one-chromosome-out jackknife on sites, (E) leave-one-
library-out and leave-one-collection-out.
Usage: python estimate.py COUNTDIR OUTDIR
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

RES = Path('/data2/codex/research/investigations')
SEED = 20261219
B_LIB = 20000
B_SITE = 2000
EST = ['RoM', 'MoL_p1', 'MoL_p0.5', 'MoL_cpm0.1', 'RoM_trim10']


def log(*a):
    print(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), *a, flush=True)


# ---------- per-library statistics ----------

def trimmed(x, frac=0.1):
    # x: sites x libraries; trim each column's tails.
    return stats.trim_mean(x, frac, axis=0)


def stat_groups(n, depth, a, b, est):
    """n: sites x libs counts; a, b: weight vectors (sum 1) for high/late and low/early groups."""
    if est == 'RoM':
        return np.log2((a @ n) / (b @ n))
    if est.startswith('MoL_p'):
        p = float(est[5:])
        y = np.log2(n + p)
        return a @ y - b @ y
    if est == 'MoL_cpm0.1':
        y = np.log2(1e6 * n / depth[None, :] + 0.1)
        return a @ y - b @ y
    raise ValueError(est)


def stat_trim(n, ia, ib):
    return np.log2(trimmed(n[ia]) / trimmed(n[ib]))


# ---------- genotype effects ----------

def ols_effect(y, mut, coll):
    """Genotype coefficient with collection indicators; returns (delta, se, df)."""
    levels = sorted(set(coll))
    X = np.column_stack([mut.astype(float)] + [(coll == c).astype(float) for c in levels])
    # Drop collections with no genotype contrast; they only absorb their own intercepts.
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    rank = np.linalg.matrix_rank(X)
    df = len(y) - rank
    resid = y - X @ beta
    xtx = np.linalg.pinv(X.T @ X)
    se = np.sqrt((resid @ resid) / df * xtx[0, 0]) if df > 0 else np.nan
    return beta[0], se, df


def welch(y, mut):
    a, b = y[~mut], y[mut]
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    return b.mean() - a.mean(), np.sqrt(va + vb), df


def ci(d, se, df):
    h = stats.t.ppf(0.975, df) * se
    return d - h, d + h


def combine(e, a):
    d = a[0] - e[0]
    v1, v2 = e[1] ** 2, a[1] ** 2
    df = (v1 + v2) ** 2 / (v1 ** 2 / e[2] + v2 ** 2 / a[2])
    return d, np.sqrt(v1 + v2), df


def effects(vals, libs, keep=None):
    """vals: per-library statistic (array over libs). Returns dict of per-age and interaction results."""
    keep = np.ones(len(libs), bool) if keep is None else keep
    out = {}
    for adj in ['collection', 'unadjusted']:
        res = {}
        for stage in ['P12', 'adult']:
            m = keep & libs.stage.eq(stage).to_numpy()
            y = vals[m]
            mut = libs['gt'].eq('mut').to_numpy()[m]
            coll = libs.collection.to_numpy()[m]
            res[stage] = ols_effect(y, mut, coll) if adj == 'collection' else welch(y, mut)
        res['interaction'] = combine(res['P12'], res['adult'])
        for k, (d, se, df) in res.items():
            lo, hi = ci(d, se, df)
            out[(adj, k)] = dict(delta=d, se=se, df=df, lo=lo, hi=hi)
    return out


def separation(vals, libs, stage):
    m = libs.stage.eq(stage).to_numpy()
    mut = libs['gt'].eq('mut').to_numpy()
    a, b = vals[m & ~mut], vals[m & mut]
    return dict(min_mut_minus_max_ctrl=b.min() - a.max(), max_mut_minus_min_ctrl=b.max() - a.min())


# ---------- resampling ----------

def lib_bootstrap(vals, libs, rng, scheme):
    stage = libs.stage.to_numpy()
    gt = libs['gt'].to_numpy()
    coll = libs.collection.to_numpy()
    mut = gt == 'mut'
    if scheme == 'A':
        cells = [np.flatnonzero((stage == s) & (gt == g)) for s in ['P12', 'adult'] for g in ['ctrl', 'mut']]
    else:
        cells = [np.flatnonzero((coll == c) & (gt == g)) for c in sorted(set(coll)) for g in ['ctrl', 'mut']]
    out = np.empty((B_LIB, 3))
    for b in range(B_LIB):
        idx = np.concatenate([rng.choice(c, size=len(c), replace=True) for c in cells])
        y = vals[idx]
        r = []
        for s in ['P12', 'adult']:
            m = stage[idx] == s
            if scheme == 'A':
                r.append(y[m & mut[idx]].mean() - y[m & ~mut[idx]].mean())
            else:
                r.append(ols_effect(y[m], mut[idx][m], coll[idx][m])[0])
        out[b] = [r[0], r[1], r[1] - r[0]]
    return out


def summarize_boot(x, point):
    return dict(boot_mean=x.mean(), boot_sd=x.std(ddof=1), boot_lo=np.quantile(x, .025), boot_hi=np.quantile(x, .975),
                frac_same_sign=np.mean(np.sign(x) == np.sign(point)))


# ---------- panels ----------

def frank_groups(c):
    f = c.panel.eq('frank').to_numpy()
    late = f & c.label.eq('Late').to_numpy()
    early = f & c.label.eq('Early').to_numpy()
    assert late.sum() == 5524 and early.sum() == 4986
    a = late / late.sum()
    b = early / early.sum()
    return a, b, late, early


def history_weights(c, model):
    h = pd.read_parquet(RES / 'nuclear/results/history_weights.parquet')
    lin = c[c.panel.eq('lineage')]
    pos = pd.Series(np.flatnonzero(c.panel.eq('lineage').to_numpy()), index=lin.source_index.to_numpy())
    w = {}
    for target in ['Frank', 'Zhao']:
        y = h[(h.target == target) & (h.model == model)]
        assert y.source_index.is_unique
        rows = pos.loc[y.source_index.to_numpy()].to_numpy()
        assert np.array_equal(c.center.to_numpy()[rows], y.center.to_numpy())
        a = np.zeros(len(c)); b = np.zeros(len(c))
        a[rows] = y.w_high.to_numpy(); b[rows] = y.w_low.to_numpy()
        assert np.isclose(a.sum(), 1) and np.isclose(b.sum(), 1) and np.all(a * b == 0)
        w[target] = (a, b)
    return w


def per_library(n, depth, spec, est):
    """spec: ('pair', a, b, ia, ib) for one contrast or ('diff', (a1,b1), (a2,b2)) for Frank minus Zhao."""
    if spec[0] == 'pair':
        _, a, b, ia, ib = spec
        if est == 'RoM_trim10':
            return stat_trim(n, ia, ib)
        return stat_groups(n, depth, a, b, est)
    _, (a1, b1), (a2, b2) = spec
    return stat_groups(n, depth, a1, b1, est) - stat_groups(n, depth, a2, b2, est)


def site_resample(spec, rng):
    """Resample sites within each group (with replacement), keeping group sizes; weights renormalized."""
    def one(a, b):
        out = []
        for w in (a, b):
            idx = np.flatnonzero(w > 0)
            pick = rng.choice(idx, size=len(idx), replace=True)
            v = np.bincount(pick, weights=w[pick], minlength=len(w))
            out.append(v / v.sum())
        return out
    if spec[0] == 'pair':
        a, b = one(spec[1], spec[2])
        return ('pair', a, b, None, None)
    return ('diff', tuple(one(*spec[1])), tuple(one(*spec[2])))


def restrict(spec, mask):
    def r(w):
        v = w * mask
        return v / v.sum()
    if spec[0] == 'pair':
        _, a, b, ia, ib = spec
        return ('pair', r(a), r(b), ia & mask, ib & mask)
    return ('diff', tuple(map(r, spec[1])), tuple(map(r, spec[2])))


def run(countdir, outdir):
    countdir, outdir = Path(countdir), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    libs = pd.read_csv(countdir / 'libraries.tsv', sep='\t')
    rng = np.random.default_rng(SEED)
    analyses = []
    for filt in ['unique', 'all']:
        c = pd.read_csv(countdir / f'counts_{filt}.tsv.gz', sep='\t')
        n = c[libs['sample']].to_numpy(dtype=float)
        depth = libs[f'total_{filt}'].to_numpy(dtype=float)
        a, b, ia, ib = frank_groups(c)
        analyses.append((filt, 'frank_late_early', ('pair', a, b, ia, ib), c, n, depth))
        for model in ['all_measured', 'raw']:
            w = history_weights(c, model)
            analyses.append((filt, f'history_{model}_Frank_minus_Zhao', ('diff', w['Frank'], w['Zhao']), c, n, depth))
            for t in ['Frank', 'Zhao']:
                analyses.append((filt, f'history_{model}_{t}', ('pair', *w[t], None, None), c, n, depth))
    main_rows, lib_rows, boot_rows, loo_rows, site_rows = [], [], [], [], []
    for filt, name, spec, c, n, depth in analyses:
        ests = EST if (spec[0] == 'pair' and spec[3] is not None) else [e for e in EST if e != 'RoM_trim10']
        for est in ests:
            vals = per_library(n, depth, spec, est)
            for s, v in zip(libs['sample'], vals):
                lib_rows.append(dict(filter=filt, analysis=name, estimator=est, sample=s, value=v))
            eff = effects(vals, libs)
            for (adj, k), r in eff.items():
                row = dict(filter=filt, analysis=name, estimator=est, adjust=adj, term=k, **r)
                if k != 'interaction':
                    row.update(separation(vals, libs, k))
                main_rows.append(row)
            heavy = filt == 'unique' and (name == 'frank_late_early' or 'Frank_minus_Zhao' in name)
            if not heavy:
                continue
            # (A)/(B) library bootstrap
            for scheme in ['A', 'B']:
                bt = lib_bootstrap(vals, libs, rng, scheme)
                adj = 'unadjusted' if scheme == 'A' else 'collection'
                for j, k in enumerate(['P12', 'adult', 'interaction']):
                    boot_rows.append(dict(filter=filt, analysis=name, estimator=est, scheme=scheme, term=k,
                                          point=eff[(adj, k)]['delta'], **summarize_boot(bt[:, j], eff[(adj, k)]['delta'])))
            # (E) leave-one-library-out and leave-one-collection-out
            for j, s in enumerate(libs['sample']):
                keep = np.ones(len(libs), bool); keep[j] = False
                e2 = effects(vals, libs, keep)
                for (adj, k), r in e2.items():
                    loo_rows.append(dict(filter=filt, analysis=name, estimator=est, dropped=s, kind='library',
                                         adjust=adj, term=k, delta=r['delta'], lo=r['lo'], hi=r['hi'], df=r['df']))
            for cl in sorted(set(libs.collection)):
                keep = libs.collection.ne(cl).to_numpy()
                e2 = effects(vals, libs, keep)
                for (adj, k), r in e2.items():
                    loo_rows.append(dict(filter=filt, analysis=name, estimator=est, dropped=cl, kind='collection',
                                         adjust=adj, term=k, delta=r['delta'], lo=r['lo'], hi=r['hi'], df=r['df']))
            # (C) site bootstrap and (D) chromosome jackknife, collection-adjusted, RoM and MoL_p1 only
            if est not in ['RoM', 'MoL_p1']:
                continue
            sb = np.empty((B_SITE, 3))
            for bi in range(B_SITE):
                sp = site_resample(spec, rng)
                v = per_library(n, depth, sp, est)
                e2 = effects(v, libs)
                sb[bi] = [e2[('collection', k)]['delta'] for k in ['P12', 'adult', 'interaction']]
            chroms = sorted(c.chrom.unique())
            jk = []
            for ch in chroms:
                mask = (c.chrom != ch).to_numpy()
                v = per_library(n, depth, restrict(spec, mask), est)
                e2 = effects(v, libs)
                jk.append([e2[('collection', k)]['delta'] for k in ['P12', 'adult', 'interaction']])
            jk = np.array(jk)
            g = len(chroms)
            jk_se = np.sqrt((g - 1) / g * ((jk - jk.mean(0)) ** 2).sum(0))
            for j, k in enumerate(['P12', 'adult', 'interaction']):
                pt = effects(vals, libs)[('collection', k)]
                site_rows.append(dict(filter=filt, analysis=name, estimator=est, term=k, point=pt['delta'], library_se=pt['se'],
                                      site_boot_sd=sb[:, j].std(ddof=1), site_boot_lo=np.quantile(sb[:, j], .025),
                                      site_boot_hi=np.quantile(sb[:, j], .975), chrom_jackknife_se=jk_se[j],
                                      chrom_min=jk[:, j].min(), chrom_max=jk[:, j].max(),
                                      combined_se=np.sqrt(pt['se'] ** 2 + max(sb[:, j].var(ddof=1), jk_se[j] ** 2))))
            log('done', filt, name, est)
    for rows, fname in [(main_rows, 'effects.tsv'), (lib_rows, 'library_values.tsv'), (boot_rows, 'library_bootstrap.tsv'),
                        (loo_rows, 'leave_one_out.tsv'), (site_rows, 'site_resampling.tsv')]:
        pd.DataFrame(rows).to_csv(outdir / fname, sep='\t', index=False, float_format='%.6g')
    log('wrote', outdir)


if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2])
