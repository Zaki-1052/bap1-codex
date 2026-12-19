# research/reviews/opus_audit/gst_runs/code/compare_runs.py
"""Call overlap and sign concordance between the Feb and Aug adult GST tables.

Both tables test the same 14 libraries (see identity.py). Feb: 202,650 summit
windows (~401 bp) of the default consensus. Aug: 36,804 wider regions of an
unidentified "filtered" region set, summits=FALSE. Fold is mutant minus control
in both (Conc_mut - Conc_ctrl direction verified in the log).

Three states in the other run: not tested (no overlapping region), tested but
not called (FDR >= .05), called (same or opposite sign). Feb windows are
assigned to the Aug region they overlap most. An Aug region's Feb status uses
all overlapping Feb windows: any same-sign call, any opposite-sign call, or
mixed (both). Primary set: autosomes. Sensitivity: also drop regions touching
the Math1-Cre blacklist (tads/cre_artifact_blacklist.bed).
Outputs: results/run_overlap_states.tsv, results/run_sign_concordance.tsv,
results/aug_regions_feb_status.tsv.gz.
"""
from pathlib import Path
import time
import numpy as np
import pandas as pd
import bioframe as bf
from scipy.stats import spearmanr

OUT = Path(__file__).resolve().parents[1] / 'results'
FEB = Path('/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt')
AUG = Path('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt')
CRE = Path('/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed')
AUTO = [f'chr{i}' for i in range(1, 20)]
Q = 0.05


def load(path, tag):
    d = pd.read_csv(path, sep='\t', usecols=['seqnames', 'start', 'end', 'Conc_ctrl', 'Conc_mut', 'Fold', 'FDR'], low_memory=False)
    d = d.rename(columns={'seqnames': 'chrom'})
    d['start'] = d.start - 1  # GRanges 1-based closed -> BED
    d['call'] = np.where(d.FDR < Q, np.sign(d.Fold), 0).astype(int)
    d['dconc'] = d.Conc_mut - d.Conc_ctrl
    d['id'] = np.arange(len(d))
    return d.add_prefix(tag + '_').rename(columns={f'{tag}_chrom': 'chrom', f'{tag}_start': 'start', f'{tag}_end': 'end'})


def state(n_tested, calls_same, calls_opp):
    if n_tested == 0:
        return 'not_tested'
    if calls_same and calls_opp:
        return 'called_mixed'
    if calls_same:
        return 'called_same'
    if calls_opp:
        return 'called_opposite'
    return 'tested_not_called'


def run(feb, aug, label):
    rows_state, rows_conc = [], []
    ov = bf.overlap(feb, aug, how='inner', suffixes=('', '_a'))
    ov['olen'] = np.minimum(ov.end, ov.end_a) - np.maximum(ov.start, ov.start_a)
    # Feb window -> best Aug region
    best = ov.sort_values('olen', ascending=False).drop_duplicates('feb_id')
    fm = feb.merge(best[['feb_id', 'aug_id_a', 'aug_call_a', 'aug_Fold_a', 'aug_FDR_a']], on='feb_id', how='left')
    fm['tested'] = fm.aug_id_a.notna()
    fm['st'] = np.select([~fm.tested, fm.aug_call_a.eq(0), fm.aug_call_a.eq(fm.feb_call) & fm.feb_call.ne(0),
                          fm.aug_call_a.ne(0) & fm.feb_call.ne(0) & fm.aug_call_a.ne(fm.feb_call)],
                         ['not_tested', 'tested_not_called', 'called_same', 'called_opposite'], 'called_(ref_not_called)')
    for grp, g in [('Feb up', fm[fm.feb_call == 1]), ('Feb down', fm[fm.feb_call == -1]), ('Feb all windows', fm)]:
        vc = g.st.value_counts()
        rows_state.append(dict(set=label, direction='Feb->Aug', group=grp, n=len(g), **{k: int(vc.get(k, 0)) for k in
                          ['not_tested', 'tested_not_called', 'called_same', 'called_opposite', 'called_(ref_not_called)']}))
    # Aug region -> Feb windows
    g = ov.groupby('aug_id_a')
    agg = pd.DataFrame({
        'n_feb': g.size(),
        'feb_up': g.feb_call.apply(lambda x: int((x == 1).sum())),
        'feb_down': g.feb_call.apply(lambda x: int((x == -1).sum())),
        'feb_fold_mean': g.feb_Fold.mean(),
        'feb_dconc_mean': g.feb_dconc.mean(),
    })
    minfdr = ov.sort_values('feb_FDR').drop_duplicates('aug_id_a').set_index('aug_id_a')
    agg['feb_fold_minfdr'] = minfdr.feb_Fold
    agg['feb_fdr_min'] = minfdr.feb_FDR
    am = aug.merge(agg, left_on='aug_id', right_index=True, how='left')
    am['n_feb'] = am.n_feb.fillna(0).astype(int)
    for c in ['feb_up', 'feb_down']:
        am[c] = am[c].fillna(0).astype(int)
    same = np.where(am.aug_call == 1, am.feb_up > 0, np.where(am.aug_call == -1, am.feb_down > 0, False))
    opp = np.where(am.aug_call == 1, am.feb_down > 0, np.where(am.aug_call == -1, am.feb_up > 0, False))
    am['st'] = [state(n, s, o) if c != 0 else ('not_tested' if n == 0 else ('tested_not_called' if (u + d) == 0 else 'called_(ref_not_called)'))
                for n, s, o, c, u, d in zip(am.n_feb, same, opp, am.aug_call, am.feb_up, am.feb_down)]
    am['feb_mixed_signs'] = (am.feb_up > 0) & (am.feb_down > 0)
    for grp, h in [('Aug up', am[am.aug_call == 1]), ('Aug down', am[am.aug_call == -1]), ('Aug all regions', am)]:
        vc = h.st.value_counts()
        rows_state.append(dict(set=label, direction='Aug->Feb', group=grp, n=len(h), **{k: int(vc.get(k, 0)) for k in
                          ['not_tested', 'tested_not_called', 'called_same', 'called_opposite', 'called_mixed', 'called_(ref_not_called)']}))
    # Sign concordance and slope on jointly tested Aug regions.
    j = am[am.n_feb > 0].copy()
    called_feb = (j.feb_up + j.feb_down) > 0
    for grp, h in [('jointly tested', j), ('called in either', j[(j.aug_call != 0) | called_feb]),
                   ('called in both', j[(j.aug_call != 0) & called_feb]),
                   ('called in both, Feb windows single-signed', j[(j.aug_call != 0) & called_feb & ~j.feb_mixed_signs])]:
        for feb_stat in ['feb_fold_minfdr', 'feb_fold_mean', 'feb_dconc_mean']:
            x = h[feb_stat]; y = h.aug_Fold if feb_stat != 'feb_dconc_mean' else h.aug_dconc
            agree = (np.sign(x) == np.sign(y)).mean()
            slope = np.polyfit(x, y, 1)[0] if len(h) > 2 else np.nan
            rows_conc.append(dict(set=label, group=grp, feb_statistic=feb_stat, n=len(h), sign_agree=agree,
                                  pearson=np.corrcoef(x, y)[0, 1], spearman=spearmanr(x, y)[0], slope_aug_on_feb=slope,
                                  median_aug=float(np.median(y)), median_feb=float(np.median(x))))
    mixed = am[(am.aug_call != 0) & am.feb_mixed_signs]
    print(label, 'Aug calls whose Feb windows include both up and down calls:', len(mixed))
    return rows_state, rows_conc, am


def main():
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'start')
    feb = load(FEB, 'feb'); aug = load(AUG, 'aug')
    for t, d in [('feb', feb), ('aug', aug)]:
        print(t, 'rows', len(d), 'autosomal', d.chrom.isin(AUTO).sum(), 'calls up/down', (d[t + '_call'] == 1).sum(), (d[t + '_call'] == -1).sum(),
              'sign(Fold)==sign(Conc_mut-Conc_ctrl):', round((np.sign(d[t + '_Fold']) == np.sign(d[t + '_dconc'])).mean(), 4),
              'among calls:', round((np.sign(d.loc[d[t + '_call'] != 0, t + '_Fold']) == np.sign(d.loc[d[t + '_call'] != 0, t + '_dconc'])).mean(), 4))
    cre = pd.read_csv(CRE, sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 'start', 'end'])
    allstate, allconc = [], []
    fa, aa = feb[feb.chrom.isin(AUTO)], aug[aug.chrom.isin(AUTO)]
    s, c, am = run(fa, aa, 'autosomes')
    allstate += s; allconc += c
    am.to_csv(OUT / 'aug_regions_feb_status.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})
    fc = fa[bf.count_overlaps(fa, cre)['count'].eq(0).values]
    ac = aa[bf.count_overlaps(aa, cre)['count'].eq(0).values]
    print('Cre blacklist removes Feb', len(fa) - len(fc), 'Aug', len(aa) - len(ac))
    s, c, _ = run(fc, ac, 'autosomes minus Cre blacklist')
    allstate += s; allconc += c
    st = pd.DataFrame(allstate); cc = pd.DataFrame(allconc)
    st.to_csv(OUT / 'run_overlap_states.tsv', sep='\t', index=False)
    cc.to_csv(OUT / 'run_sign_concordance.tsv', sep='\t', index=False)
    with pd.option_context('display.width', 250, 'display.max_columns', 20):
        print(st.to_string(index=False))
        print(cc.round(4).to_string(index=False))
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'done')


if __name__ == '__main__':
    main()
