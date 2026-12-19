# research/reviews/opus_audit/gst_runs/code/age_ratios.py
"""Descriptive log2 ratios of DiffBind-normalized means for the age contrasts,
as a fast cross-check of the DESeq2 models in age_run.R.

Per genotype, on regions with mean normalized count >= 10 (all 15 libraries):
  age_all     adult (8) vs young (7) group means: the lab contrast
  W_260404    260404 adult (1) vs 260404 P12 (2): age within one run
  run_young   260226 P13 (5) vs 260404 P12 (2): run, same age (one day apart)
  run_adult   250917 adult (5) vs 250724 P90 (2): run, both adult
  run_adult2  250917 adult (5) vs 260404 adult (1): run, both adult
  age_x_run   250917 adult (5) vs 260226 P13 (5): age + run, no shared run
Reports SD and median of each ratio, its correlation with the lab age Fold
(oriented adult minus young), and the fraction of lab calls whose sign it
reproduces. Pseudocount 1 on normalized means.
Second table (disjoint samples, no circularity): select regions on the
cross-run age contrast age_x_run (250917 adult vs 260226 P13; neither run
contributes to W) and ask whether the within-run ratio W_260404 has the same
sign. A pure run artifact predicts 50% agreement and W near 0.
Output: results/age_ratios.tsv, results/age_within_run_replication.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
DPA = Path('/data2/rs_256/workdir/DPA/MeCP2')


def lr(n, a, b):
    return np.log2(n[a].mean(1) + 1) - np.log2(n[b].mean(1) + 1)


def main():
    smp = pd.read_csv(HERE / 'results/age_samples.tsv', sep='\t')
    rows = []
    rep = []
    for g in ['ctrl', 'mut']:
        s = smp[smp.genotype == g]
        n = pd.read_csv(DPA / f'MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_normalized_counts.csv')
        lab = pd.read_csv(DPA / f'MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_diffbind_results.txt', sep='\t')
        m = n.merge(lab[['seqnames', 'start', 'end', 'Fold', 'FDR']], on=['seqnames', 'start', 'end'], validate='1:1')
        assert len(m) == len(n) == len(lab)
        lab_lfc = -m.Fold  # lab Fold is young minus adult (age_table_summary.py)
        call = np.where(m.FDR < .05, np.sign(lab_lfc), 0)
        sel = lambda **kw: s.loc[np.logical_and.reduce([s[k] == v for k, v in kw.items()]), 'column'].tolist()
        groups = {
            'age_all (lab: adult 8 vs young 7)': (s.loc[s.age == 'adult', 'column'].tolist(), s.loc[s.age == 'young', 'column'].tolist()),
            'W_260404 (260404 adult 1 vs 260404 P12 2)': (sel(run=260404, age='adult'), sel(run=260404, age='young')),
            'run_young (260226 P13 5 vs 260404 P12 2)': (sel(run=260226), sel(run=260404, age='young')),
            'run_adult (250917 adult 5 vs 250724 P90 2)': (sel(run=250917), sel(run=250724)),
            'run_adult2 (250917 adult 5 vs 260404 adult 1)': (sel(run=250917), sel(run=260404, age='adult')),
            'age_x_run (250917 adult 5 vs 260226 P13 5)': (sel(run=250917), sel(run=260226)),
        }
        cols = s.column.tolist()
        expr = m[cols].mean(1) >= 10
        for name, (a, b) in groups.items():
            assert len(a) and len(b), name
            x = lr(m, a, b)
            rows.append(dict(genotype=g, ratio=name, n_a=len(a), n_b=len(b), n_regions=int(expr.sum()),
                             sd=float(x[expr].std()), median=float(x[expr].median()),
                             frac_abs_gt1=float((x[expr].abs() > 1).mean()),
                             r_with_lab_age=float(np.corrcoef(x[expr], lab_lfc[expr])[0, 1]),
                             agree_lab_adult_higher=float((x[call == 1] > 0).mean()),
                             agree_lab_young_higher=float((x[call == -1] < 0).mean()),
                             median_at_lab_adult_higher=float(x[call == 1].median()),
                             median_at_lab_young_higher=float(x[call == -1].median())))
        # Disjoint replication of the age direction within run 260404.
        D = lr(m, *groups['age_x_run (250917 adult 5 vs 260226 P13 5)'])
        W = lr(m, *groups['W_260404 (260404 adult 1 vs 260404 P12 2)'])
        for thr in [1, 2]:
            for sign, lab_ in [(1, 'adult-higher'), (-1, 'young-higher')]:
                pick = expr & (sign * D > thr)
                rep.append(dict(genotype=g, selection=f'age_x_run {lab_}, |log2 ratio| > {thr}', n=int(pick.sum()),
                                frac_W_same_sign=float((np.sign(W[pick]) == sign).mean()),
                                median_D=float(D[pick].median()), median_W=float(W[pick].median())))
        ok = expr
        rep.append(dict(genotype=g, selection='all regions mean >= 10: slope of W on age_x_run', n=int(ok.sum()),
                        frac_W_same_sign=float((np.sign(W[ok]) == np.sign(D[ok])).mean()),
                        median_D=float(np.polyfit(D[ok], W[ok], 1)[0]), median_W=float(np.corrcoef(D[ok], W[ok])[0, 1])))
    r = pd.DataFrame(rows)
    with pd.option_context('display.width', 250, 'display.max_columns', 20):
        print(r.round(3).to_string(index=False))
    r.to_csv(HERE / 'results/age_ratios.tsv', sep='\t', index=False)
    q = pd.DataFrame(rep)
    print('Last row per genotype: median_D column holds the slope, median_W the Pearson r.')
    print(q.round(3).to_string(index=False))
    q.to_csv(HERE / 'results/age_within_run_replication.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
