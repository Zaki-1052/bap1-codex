# research/reviews/opus_audit/astra_timing/verify/code/vestimate.py
"""Verifier estimates for audit unit astra_timing (W3-13), written independently of the auditor's
estimate.py / compression.py.

Inputs: verify/results/counts.parquet and libraries.tsv (vcount.py), track_library_values.tsv
(vtracks.py), Astra's history_weights.parquet (all_measured model), auditor's counts_unique.tsv.gz
(identity comparison only).
Outputs (verify/results/): count_identity.tsv, frank_effects.tsv, kappa.tsv, kappa_loo.tsv,
kappa_background_sweep.tsv, history_effects.tsv, history_jackknife.tsv, history_block_jackknife.tsv
"""
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

R = Path('/data2/codex/research')
V = R / 'reviews/opus_audit/astra_timing/verify/results'
AUD = R / 'reviews/opus_audit/astra_timing/results'
AUTO = [f'chr{i}' for i in range(1, 20)]
# mm10 autosome lengths (UCSC chromInfo), used only for the uniform-background sweep.
MM10 = dict(chr1=195471971, chr2=182113224, chr3=160039680, chr4=156508116, chr5=151834684, chr6=149736546,
            chr7=145441459, chr8=129401213, chr9=124595110, chr10=130694993, chr11=122082543, chr12=120129022,
            chr13=120421639, chr14=124902244, chr15=104043685, chr16=98207768, chr17=94987271, chr18=90702639,
            chr19=61431566)


def log(*a):
    print(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), *a, flush=True)


def age_effect(y, libs, stage, adjust):
    d = libs.assign(y=y)
    d = d[d.stage == stage]
    d = d.assign(mut=(d['gt'] == 'mut').astype(float))
    form = 'y ~ mut + C(collection)' if adjust else 'y ~ mut'
    if adjust:
        f = smf.ols(form, d).fit()
        return f.params['mut'], f.bse['mut'], f.df_resid
    a, b = d.y[d.mut == 0], d.y[d.mut == 1]
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    return b.mean() - a.mean(), np.sqrt(va + vb), (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))


def ws(e1, e2):
    v1, v2 = e1[1] ** 2, e2[1] ** 2
    return e2[0] - e1[0], np.sqrt(v1 + v2), (v1 + v2) ** 2 / (v1 ** 2 / e1[2] + v2 ** 2 / e2[2])


def row(name, d, se, df):
    h = stats.t.ppf(.975, df) * se
    return dict(contrast=name, delta=d, se=se, df=df, lo=d - h, hi=d + h)


def effects(y, libs, label):
    out = []
    for adj in [True, False]:
        p, a = age_effect(y, libs, 'P12', adj), age_effect(y, libs, 'adult', adj)
        i = ws(p, a)
        tag = 'collection' if adj else 'welch'
        out += [row(f'{label}|{tag}|P12', *p), row(f'{label}|{tag}|adult', *a), row(f'{label}|{tag}|adult_minus_P12', *i)]
    # joint pooled-variance model, collections nested in stage
    d = libs.assign(y=y, mut=(libs['gt'] == 'mut').astype(float), adult=(libs.stage == 'adult').astype(float))
    f = smf.ols('y ~ mut + mut:adult + C(collection)', d).fit()
    out.append(row(f'{label}|joint_pooled|adult_minus_P12', f.params['mut:adult'], f.bse['mut:adult'], f.df_resid))
    return out


def separation(y, libs):
    res = {}
    for s in ['P12', 'adult']:
        c = y[(libs.stage == s) & (libs['gt'] == 'ctrl')]
        m = y[(libs.stage == s) & (libs['gt'] == 'mut')]
        res[s] = (m.min() - c.max(), m.max() - c.min())
    return res


def kappa_of(y, libs):
    k = {}
    for s in ['P12', 'adult']:
        c = y[((libs.stage == s) & (libs['gt'] == 'ctrl')).to_numpy()]
        m = y[((libs.stage == s) & (libs['gt'] == 'mut')).to_numpy()]
        cm, mm = c.mean(), m.mean()
        kap = 1 - mm / cm
        # delta method for 1 - m/c with independent group means
        vm = (m.var(ddof=1) / len(m)) / cm ** 2
        vc = (mm ** 2) * (c.var(ddof=1) / len(c)) / cm ** 4
        # components and their df, for a Satterthwaite t reference
        k[s] = (kap, np.sqrt(vm + vc), cm, mm - cm, [(vm, len(m) - 1), (vc, len(c) - 1)])
    return k


def diff_t(kk):
    """kappa_P12 - kappa_adult with Satterthwaite df over the four group-variance components."""
    comps = kk['P12'][4] + kk['adult'][4]
    v = sum(x for x, _ in comps)
    df = v ** 2 / sum(x ** 2 / f for x, f in comps)
    d = kk['P12'][0] - kk['adult'][0]
    h = stats.t.ppf(.975, df) * np.sqrt(v)
    return d, np.sqrt(v), df, d - h, d + h


def main():
    log('start')
    libs = pd.read_csv(V / 'libraries.tsv', sep='\t')
    cnt = pd.read_parquet(V / 'counts.parquet')
    samples = libs['sample'].tolist()
    core = cnt[[f'{s}|core' for s in samples]].to_numpy(float)
    far = cnt[[f'{s}|far' for s in samples]].to_numpy(float)

    # ---- 1. identity with the auditor's counts (core window, unique filter)
    a = pd.read_csv(AUD / 'counts/counts_unique.tsv.gz', sep='\t')
    ident = []
    for panel, apanel in [('frank', 'frank'), ('history', 'lineage')]:
        mine = cnt[cnt.panel == panel][['chrom', 'center'] + [f'{s}|core' for s in samples]]
        mine.columns = ['chrom', 'center'] + samples
        theirs = a[a.panel == apanel][['chrom', 'center'] + samples].drop_duplicates(['chrom', 'center'])
        j = mine.merge(theirs, on=['chrom', 'center'], suffixes=('_v', '_a'), how='left', validate='one_to_one')
        miss = j[samples[0] + '_a'].isna().sum()
        eq = sum(int((j[s + '_v'] == j[s + '_a']).sum()) for s in samples)
        ident.append(dict(panel=panel, sites=len(mine), missing_in_auditor=int(miss), equal_values=eq, total_values=len(mine) * len(samples)))
    ident = pd.DataFrame(ident)
    ident.to_csv(V / 'count_identity.tsv', sep='\t', index=False)
    log('identity\n' + ident.to_string(index=False))
    tot_ok = libs.merge(pd.read_csv(AUD / 'counts/libraries.tsv', sep='\t')[['sample', 'total_unique']], on='sample', suffixes=('', '_aud'))
    log('library totals equal to auditor:', bool((tot_ok.total_unique == tot_ok.total_unique_aud).all()))
    astra_tot = pd.concat([pd.read_csv(R / f'investigations/fragments/results/H3K27ac{t}_libraries.tsv', sep='\t')[['public_name', 'unique']] for t in ['Early', 'Late']])
    tot2 = libs.merge(astra_tot, left_on='sample', right_on='public_name')
    log('library totals equal to Astra unique column:', bool((tot2.total_unique == tot2.unique).all()))

    # ---- 2. Frank late/early contrast
    fr = (cnt.panel == 'frank').to_numpy()
    late = fr & (cnt.label == 'Late').to_numpy()
    early = fr & (cnt.label == 'Early').to_numpy()
    assert late.sum() == 5524 and early.sum() == 4986
    rom = np.log2(core[late].mean(0) / core[early].mean(0))
    mol1 = np.log2(core[late] + 1).mean(0) - np.log2(core[early] + 1).mean(0)
    tr = pd.read_csv(V / 'track_library_values.tsv', sep='\t').set_index('sample').loc[samples]
    rows = []
    series = dict(frag_RoM=rom, frag_MoL_p1=mol1, track_RoM_zero=tr.RoM_zero.to_numpy(), track_RoM_covered=tr.RoM_covered.to_numpy())
    for k, y in series.items():
        rows += effects(pd.Series(y), libs, k)
        sep = separation(pd.Series(y), libs)
        log(k, 'separation (min mut - max ctrl, max mut - min ctrl)', {s: tuple(round(x, 3) for x in v) for s, v in sep.items()})
    fe = pd.DataFrame(rows)
    fe.to_csv(V / 'frank_effects.tsv', sep='\t', index=False, float_format='%.5g')
    log('frank\n' + fe.round(3).to_string(index=False))
    pd.DataFrame(dict(sample=samples, stage=libs.stage, gt=libs['gt'], frag_RoM=rom, frag_MoL_p1=mol1,
                      track_RoM_zero=tr.RoM_zero.to_numpy())).to_csv(V / 'frank_library_values.tsv', sep='\t', index=False, float_format='%.5g')

    # ---- 3. kappa (fractional loss of separation) and its age difference
    bgfar = far * 1001 / 16000.0
    sub = core - bgfar
    rom_bg = np.log2(sub[late].mean(0) / sub[early].mean(0))
    enr = np.log2(core[late].mean(0) / bgfar[late].mean(0)) - np.log2(core[early].mean(0) / bgfar[early].mean(0))
    kr = []
    for k, y in dict(frag_RoM=rom, frag_MoL_p1=mol1, track_RoM_zero=tr.RoM_zero.to_numpy(), frag_RoM_farflank_sub=rom_bg,
                     frag_local_enrichment=enr).items():
        kk = kappa_of(y, libs)
        d, dse, ddf, tlo, thi = diff_t(kk)
        kr.append(dict(series=k, ctrl_P12=kk['P12'][2], ctrl_adult=kk['adult'][2], eff_P12=kk['P12'][3], eff_adult=kk['adult'][3],
                       kappa_P12=kk['P12'][0], se_P12=kk['P12'][1], kappa_adult=kk['adult'][0], se_adult=kk['adult'][1],
                       kappa_diff=d, diff_se=dse, z_lo=d - 1.96 * dse, z_hi=d + 1.96 * dse, satt_df=ddf, t_lo=tlo, t_hi=thi,
                       interaction=kk['adult'][3] - kk['P12'][3],
                       pred_common_mean_kappa=-(kk['P12'][0] + kk['adult'][0]) / 2 * (abs(kk['P12'][2]) + abs(kk['adult'][2])),
                       algebraic_gap=d * (abs(kk['adult'][2]) - abs(kk['P12'][2])) / 2))
    kr = pd.DataFrame(kr)
    kr.to_csv(V / 'kappa.tsv', sep='\t', index=False, float_format='%.5g')
    log('kappa\n' + kr.round(3).to_string(index=False))

    # leave-one-library-out on kappa difference
    loo = []
    for k, y in dict(frag_RoM=rom, frag_MoL_p1=mol1, frag_RoM_farflank_sub=rom_bg).items():
        for j, s in enumerate(samples):
            keep = np.ones(len(samples), bool); keep[j] = False
            kk = kappa_of(y[keep], libs[keep].reset_index(drop=True))
            loo.append(dict(series=k, dropped=s, kappa_P12=kk['P12'][0], kappa_adult=kk['adult'][0], diff=kk['P12'][0] - kk['adult'][0]))
    loo = pd.DataFrame(loo)
    loo.to_csv(V / 'kappa_loo.tsv', sep='\t', index=False, float_format='%.5g')
    log('kappa LOO range\n' + loo.groupby('series')['diff'].agg(['min', 'max']).round(3).to_string())

    # uniform background sweep: b = lambda * N * 1001 / G per site, G = readable (non-N) autosomal bp
    # of the lab's masked mm10 reference (investigations/masking/results/sequence.tsv: length - N_historical).
    seq = pd.read_csv(R / 'investigations/masking/results/sequence.tsv', sep='\t')
    seq = seq[seq.chrom.isin(AUTO)]
    assert len(seq) == 19
    G = float((seq.length - seq.N_historical).sum())
    log('readable autosomal bp (lab masked reference):', int(G), 'vs full length', sum(MM10.values()))
    tot = libs.total_unique.to_numpy(float)
    sw = []
    for lam in np.round(np.arange(0, 1.0001, 0.025), 3):
        b = lam * tot * 1001 / G
        le, ee = core[late].mean(0) - b, core[early].mean(0) - b
        if np.any(le <= 0) or np.any(ee <= 0):
            sw.append(dict(lam=lam, valid=False, early_mean_min=ee.min())); continue
        y = np.log2(le / ee)
        kk = kappa_of(y, libs)
        d, dse, ddf, tlo, thi = diff_t(kk)
        sw.append(dict(lam=lam, valid=True, bg_per_site_median=np.median(b), early_mean_min=ee.min(),
                       kappa_P12=kk['P12'][0], kappa_adult=kk['adult'][0], diff=d, diff_se=dse, t_lo=tlo, t_hi=thi,
                       eff_P12=kk['P12'][3], eff_adult=kk['adult'][3]))
    sw = pd.DataFrame(sw)
    sw.to_csv(V / 'kappa_background_sweep.tsv', sep='\t', index=False, float_format='%.5g')
    log('sweep\n' + sw.round(3).to_string(index=False))
    # uniform-expectation relative to observed flank (how much of flank is 'uniform')
    flank_per_site = bgfar[fr].mean(0)
    unif = tot * 1001 / G
    log('far-flank per 1001 bp / readable-territory uniform expectation, per library:',
        dict(zip(samples, np.round(flank_per_site / unif, 2))))
    # flank-only late/early contrast and core/flank enrichment at the 10,510 Frank sites, from verifier counts
    flank_rom = np.log2(far[late].mean(0) / far[early].mean(0))
    fl = []
    for k, y in dict(far_flank_RoM=flank_rom, local_enrichment=enr).items():
        fl += effects(pd.Series(y), libs, k)
    fl = pd.DataFrame(fl)
    fl.to_csv(V / 'flank_effects.tsv', sep='\t', index=False, float_format='%.5g')
    log('flank-only and enrichment effects\n' + fl[fl.contrast.str.contains('collection|joint')].round(3).to_string(index=False))

    # ---- 4. history contrast (all_measured weights)
    h = pd.read_parquet(R / 'investigations/nuclear/results/history_weights.parquet')
    h = h[h.model == 'all_measured']
    hs = cnt[cnt.panel == 'history'][['chrom', 'center']].reset_index()
    W = {}
    for t in ['Frank', 'Zhao']:
        x = h[h.target == t][['chrom', 'center', 'w_high', 'w_low']]
        j = hs.merge(x, on=['chrom', 'center'], how='left', validate='one_to_one').fillna(0)
        assert np.isclose(j.w_high.sum(), 1) and np.isclose(j.w_low.sum(), 1)
        assert np.isclose(x.w_high.sum(), 1) and np.isclose(x.w_low.sum(), 1)
        W[t] = (j.w_high.to_numpy(), j.w_low.to_numpy())
    hc = core[cnt.index[cnt.panel == 'history'].to_numpy()]
    hchrom = cnt.chrom[cnt.panel == 'history'].to_numpy()
    hcenter = cnt.center[cnt.panel == 'history'].to_numpy()

    def arms(n, wmask=None, est='RoM'):
        out = {}
        for t, (wh, wl) in W.items():
            if wmask is not None:
                wh = wh * wmask; wl = wl * wmask
                wh = wh / wh.sum(); wl = wl / wl.sum()
            if est == 'RoM':
                out[t] = np.log2((wh @ n) / (wl @ n))
            else:
                y = np.log2(n + 1)
                out[t] = wh @ y - wl @ y
        out['direct'] = out['Frank'] - out['Zhao']
        return out

    hr = []
    for est in ['RoM', 'MoL_p1']:
        ar = arms(hc, est=est)
        for t, y in ar.items():
            hr += [dict(est=est, arm=t, **r) for r in effects(pd.Series(y), libs, f'history_{t}')]
    hr = pd.DataFrame(hr)
    hr.to_csv(V / 'history_effects.tsv', sep='\t', index=False, float_format='%.5g')
    log('history\n' + hr[hr.contrast.str.contains('collection|joint')].round(3).to_string(index=False))

    # chromosome jackknife on sites (libraries fixed, weights renormalised), collection-adjusted effects
    def adj_effects(y):
        p, a = age_effect(pd.Series(y), libs, 'P12', True), age_effect(pd.Series(y), libs, 'adult', True)
        return p[0], a[0], a[0] - p[0]

    full = {t: adj_effects(y) for t, y in arms(hc).items()}
    jk = []
    for ch in AUTO:
        m = (hchrom != ch).astype(float)
        ar = arms(hc, m)
        for t, y in ar.items():
            e = adj_effects(y)
            jk.append(dict(dropped=ch, arm=t, P12=e[0], adult=e[1], adult_minus_P12=e[2]))
    jk = pd.DataFrame(jk)
    jk.to_csv(V / 'history_jackknife.tsv', sep='\t', index=False, float_format='%.5g')
    g = len(AUTO)
    summ = []
    for t in ['Frank', 'Zhao', 'direct']:
        x = jk[jk.arm == t]
        for term, idx in [('P12', 0), ('adult', 1), ('adult_minus_P12', 2)]:
            v = x[term].to_numpy()
            se = np.sqrt((g - 1) / g * ((v - v.mean()) ** 2).sum())
            pseudo_infl = (g - 1) * (v.mean() - v)  # influence of each chromosome
            top = AUTO[int(np.argmax(np.abs(pseudo_infl)))]
            se_wo_top = None
            keep = np.array(AUTO) != top
            vv = v[keep]
            se_wo_top = np.sqrt((g - 2) / (g - 1) * ((vv - vv.mean()) ** 2).sum())
            summ.append(dict(arm=t, term=term, full=full[t][idx], jk_se=se, drop_min=v.min(), drop_max=v.max(),
                             most_influential=top, influence=pseudo_infl[np.argmax(np.abs(pseudo_infl))],
                             jk_se_without_most_influential=se_wo_top))
    summ = pd.DataFrame(summ)
    log('chromosome jackknife\n' + summ.round(4).to_string(index=False))
    # correlation of the two arms across chromosome deletions (adult)
    fa = jk[jk.arm == 'Frank'].adult.to_numpy(); za = jk[jk.arm == 'Zhao'].adult.to_numpy()
    log('adult arm jackknife correlation Frank vs Zhao:', round(np.corrcoef(fa, za)[0, 1], 3))

    # 10 Mb block delete-one jackknife (finer grouping, ~250 blocks) for the direct contrast
    blk = np.array([f'{c}:{int(x // 10_000_000)}' for c, x in zip(hchrom, hcenter)])
    ub = np.unique(blk)
    bj = []
    for b in ub:
        m = (blk != b).astype(float)
        e = adj_effects(arms(hc, m)['direct'])
        bj.append(e)
    bj = np.array(bj)
    G2 = len(ub)
    # weighted delete-a-group jackknife would be more exact for unequal blocks; report the simple form
    bse = np.sqrt((G2 - 1) / G2 * ((bj - bj.mean(0)) ** 2).sum(0))
    summ = pd.concat([summ, pd.DataFrame([dict(arm='direct', term=t, full=full['direct'][i], jk_se=bse[i], drop_min=bj[:, i].min(),
                                                drop_max=bj[:, i].max(), most_influential=f'10Mb blocks n={G2}')
                                           for i, t in enumerate(['P12', 'adult', 'adult_minus_P12'])])], ignore_index=True)
    summ.to_csv(V / 'history_jackknife_summary.tsv', sep='\t', index=False, float_format='%.5g')
    log('10 Mb block jackknife SE (P12, adult, adult-P12):', np.round(bse, 4), 'blocks', G2)
    log('done')


if __name__ == '__main__':
    main()
