# research/reviews/opus_audit/astra_trans/code/effects.py
"""Opus audit (unit astra_trans): expectations and contrasts from the per-library
trans marginals written by counts.py. Independent of Astra's contact_effects.py.

Estimand (stated in investigations/nuclear/trans.md, reimplemented here):
  O  = sum over ordered trans bin pairs (i on a, j on b, a != b) of C_ij f_i g_j
  M  = sum_{a != b} (sum_{i in a} f_i R_i^b)(sum_{j in b} g_j R_j^a) / T_ab
       (expectation preserving each bin's trans total with every partner chromosome)
  U  = sum_{a != b} T_ab/(n_a n_b) (sum_{i in a} f_i)(sum_{j in b} g_j)   (uniform within chromosome pair)
  G  = global-marginal alternative: E_ij = R_i R_j / S over all trans pairs of distinct chromosomes
  preference = O/M, uniform enrichment = O/U, supply = M/U, global = O/G.
One log2 value per library; Welch-Satterthwaite t intervals across libraries.

Usage: python effects.py <countsdir> <outdir>
"""
import sys, itertools, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

AUTO = [f'chr{i}' for i in range(1, 20)]
NA = 19
GROUPS = {g: [f'{g}_M{r}' for r in (1, 2, 3)] for g in ['P13_ctrl', 'P13_mut', 'adult_ctrl', 'adult_mut']}
LIBS = sum(GROUPS.values(), [])
EXTRA = ['adult_ctrl_M2_ds_to_M1', 'adult_ctrl_M3_ds_to_M1']
PAIRS = [('enh', 'enh'), ('enh_clean', 'enh_clean'), ('gene', 'gene'), ('gene_clean', 'gene_clean'),
         ('enh', 'gene'), ('lab', 'lab')]


def quantities(R, Ob, f, g, ach, omit=None):
    """R: nv x 19 marginals; Ob: 19x19 ordered observed; f,g: panel fractions on valid bins;
    ach: autosome index of each valid bin. omit: chromosome index to drop with incident pairs."""
    keep_chr = np.ones(NA, bool)
    if omit is not None:
        keep_chr[omit] = False
    T = np.zeros((NA, NA)); Ff = np.zeros((NA, NA)); Fg = np.zeros((NA, NA))
    for a in range(NA):
        m = ach == a
        T[a] = R[m].sum(0); Ff[a] = (f[m, None] * R[m]).sum(0); Fg[a] = (g[m, None] * R[m]).sum(0)
    n = np.bincount(ach, minlength=NA).astype(float)
    Sf = np.bincount(ach, weights=f, minlength=NA); Sg = np.bincount(ach, weights=g, minlength=NA)
    off = ~np.eye(NA, dtype=bool) & keep_chr[:, None] & keep_chr[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        Mab = np.where(off, Ff * Fg.T / T, 0.0)
        Uab = np.where(off, T / np.outer(n, n) * np.outer(Sf, Sg), 0.0)
    O = Ob[off].sum(); M = Mab.sum(); U = Uab.sum()
    # global marginal alternative restricted to retained chromosomes
    Rt = R[:, keep_chr].sum(1) * keep_chr[ach]
    S = Rt.sum()
    Af = np.bincount(ach, weights=f * Rt, minlength=NA); Ag = np.bincount(ach, weights=g * Rt, minlength=NA)
    G = (Af.sum() * Ag.sum() - (Af * Ag).sum()) / S
    return dict(O=O, M=M, U=U, G=G, T_sym_maxrel=float(np.nanmax(np.abs(T - T.T)[off] / T[off])))


def welch(x, y):
    x, y = np.asarray(x), np.asarray(y)
    d = y.mean() - x.mean()
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    se = np.sqrt(vx + vy)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    t = stats.t.ppf(.975, df)
    return d, se, df, d - t * se, d + t * se


def interaction(gs):
    """(adult_mut - adult_ctrl) - (P13_mut - P13_ctrl) over four independent groups."""
    sign = {'adult_mut': 1, 'adult_ctrl': -1, 'P13_mut': -1, 'P13_ctrl': 1}
    d = sum(sign[k] * np.mean(v) for k, v in gs.items())
    comps = [np.var(v, ddof=1) / len(v) for v in gs.values()]
    se = np.sqrt(sum(comps))
    df = sum(comps) ** 2 / sum(c ** 2 / (len(v) - 1) for c, v in zip(comps, gs.values()))
    t = stats.t.ppf(.975, df)
    return d, se, df, d - t * se, d + t * se


def allocation_p(vals6, obs_labels):
    """Two-sided fraction of the 20 genotype allocations within an age with |mean diff| >= observed."""
    vals6 = np.asarray(vals6)
    obs = vals6[3:].mean() - vals6[:3].mean()
    count = 0; tot = 0
    for comb in itertools.combinations(range(6), 3):
        m = np.zeros(6, bool); m[list(comb)] = True
        d = vals6[m].mean() - vals6[~m].mean()
        tot += 1; count += abs(d) >= abs(obs) - 1e-12
    return count / tot


def contrasts(lib, col):
    v = {g: lib.loc[GROUPS[g], col].to_numpy() for g in GROUPS}
    rows = []
    for name, (a, b) in {'P13 mut vs ctrl': ('P13_ctrl', 'P13_mut'), 'adult mut vs ctrl': ('adult_ctrl', 'adult_mut'),
                         'ctrl adult vs P13': ('P13_ctrl', 'adult_ctrl'), 'mut adult vs P13': ('P13_mut', 'adult_mut')}.items():
        d, se, df, lo, hi = welch(v[a], v[b])
        r = dict(contrast=name, gm_before=2 ** v[a].mean(), gm_after=2 ** v[b].mean(), log2_diff=d, se=se, df=df,
                 pct=100 * (2 ** d - 1), pct_lo=100 * (2 ** lo - 1), pct_hi=100 * (2 ** hi - 1))
        if 'mut vs ctrl' in name:
            r['allocation_p'] = allocation_p(np.r_[v[a], v[b]], None)
        rows.append(r)
    d, se, df, lo, hi = interaction(v)
    rows.append(dict(contrast='interaction (dev mut / dev ctrl)', log2_diff=d, se=se, df=df,
                     pct=100 * (2 ** d - 1), pct_lo=100 * (2 ** lo - 1), pct_hi=100 * (2 ** hi - 1)))
    return pd.DataFrame(rows)


def main():
    cdir, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
    design = np.load(cdir / 'design.npz')
    chrom = design['chrom']
    meta = json.loads((cdir / 'library_meta.json').read_text())
    rows = []
    for libname in LIBS + EXTRA:
        z = np.load(cdir / f'{libname}.npz')
        for mask in ['merged', 'encode', 'cre_only']:
            valid = z[f'{mask}__valid']
            ach = np.array([AUTO.index(c) for c in chrom[valid]])
            for kind in ['raw', 'bal']:
                R = z[f'{mask}__R_{kind}']
                assert R.shape[0] == valid.sum()
                for (p, q) in PAIRS:
                    f = design[f'panel__{p}'][valid]; g = design[f'panel__{q}'][valid]
                    Ob = z[f'{mask}__O_{kind}__{p}__{q}']
                    base = dict(library=libname, mask=mask, kind=kind, panel=f'{p}x{q}')
                    qd = quantities(R, Ob, f, g, ach)
                    rows.append(base | dict(omit='none') | qd | dict(valid_trans=R.sum() / 2, total=meta[libname]['sum']))
                    if mask == 'merged' and (p, q) in [('enh', 'enh')]:
                        for k in range(NA):
                            rows.append(base | dict(omit=AUTO[k]) | quantities(R, Ob, f, g, ach, omit=k))
    t = pd.DataFrame(rows)
    t['preference'] = t.O / t.M; t['uniform'] = t.O / t.U; t['supply'] = t.M / t.U; t['global'] = t.O / t.G
    t.to_csv(out / 'library_quantities.tsv', sep='\t', index=False, float_format='%.10g')
    print('max relative T asymmetry', t.T_sym_maxrel.max())
    prim = t.query("mask=='merged' and kind=='bal' and panel=='enhxenh' and omit=='none'").set_index('library')
    print(prim[['O', 'U', 'M', 'G', 'preference', 'uniform', 'supply', 'global', 'valid_trans', 'total']].to_string())
    raw = t.query("mask=='merged' and kind=='raw' and panel=='enhxenh' and omit=='none'").set_index('library')
    print('raw', raw.loc['adult_ctrl_M1', ['O', 'U', 'M', 'preference', 'uniform', 'valid_trans']].to_dict())
    allc = []
    for (mask, kind, panel), g in t[t.omit.eq('none')].groupby(['mask', 'kind', 'panel']):
        lib = g.set_index('library')
        for metric in ['preference', 'uniform', 'supply', 'global']:
            c = contrasts(np.log2(lib[[metric]]), metric)
            c.insert(0, 'metric', metric); c.insert(0, 'panel', panel); c.insert(0, 'kind', kind); c.insert(0, 'mask', mask)
            allc.append(c)
    C = pd.concat(allc, ignore_index=True)
    C.to_csv(out / 'contrasts.tsv', sep='\t', index=False, float_format='%.6g')
    show = C.query("mask=='merged' and kind=='bal' and panel=='enhxenh' and metric=='preference'")
    print(show.to_string(index=False))
    # leave-one-library-out on the primary estimate
    loo = []
    for drop in LIBS:
        lib = np.log2(prim.loc[[l for l in LIBS if l != drop], ['preference']])
        v = {gname: lib.loc[[l for l in GROUPS[gname] if l != drop], 'preference'].to_numpy() for gname in GROUPS}
        for name, (a, b) in {'P13 mut vs ctrl': ('P13_ctrl', 'P13_mut'), 'adult mut vs ctrl': ('adult_ctrl', 'adult_mut'),
                             'ctrl adult vs P13': ('P13_ctrl', 'adult_ctrl'), 'mut adult vs P13': ('P13_mut', 'adult_mut')}.items():
            d, se, df, lo, hi = welch(v[a], v[b])
            loo.append(dict(dropped=drop, contrast=name, pct=100 * (2 ** d - 1), pct_lo=100 * (2 ** lo - 1), pct_hi=100 * (2 ** hi - 1)))
        d, se, df, lo, hi = interaction(v)
        loo.append(dict(dropped=drop, contrast='interaction', pct=100 * (2 ** d - 1), pct_lo=100 * (2 ** lo - 1), pct_hi=100 * (2 ** hi - 1)))
    L = pd.DataFrame(loo); L.to_csv(out / 'leave_one_library_out.tsv', sep='\t', index=False, float_format='%.6g')
    print(L.pivot(index='dropped', columns='contrast', values='pct').round(2).to_string())
    # chromosome omission on the primary estimate
    om = t.query("mask=='merged' and kind=='bal' and panel=='enhxenh' and omit!='none'")
    jk = []
    for k, g in om.groupby('omit'):
        c = contrasts(np.log2(g.set_index('library')[['preference']]), 'preference'); c.insert(0, 'omit', k); jk.append(c)
    J = pd.concat(jk); J.to_csv(out / 'chromosome_omission.tsv', sep='\t', index=False, float_format='%.6g')
    print(J.groupby('contrast').pct.agg(['min', 'max']).round(2).to_string())


if __name__ == '__main__':
    main()
