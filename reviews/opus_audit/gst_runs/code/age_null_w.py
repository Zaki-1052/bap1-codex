# research/reviews/opus_audit/gst_runs/code/age_null_w.py
"""Matched null for the within-run ratio W (one 260404 adult vs two 260404 P12).

W compares one library with two from the same run. Its noise is single-library
noise, which the 5 v 2 group contrasts B and C understate. Null: within one
same-age run, one library vs two peers (all choices within 250917 adults and
within 260226 P13). Each null ratio is regressed on a cross-run age contrast D'
recomputed WITHOUT the three libraries used in the null (D' = remaining 250917
adults vs remaining 260226 P13), so the two quantities share no sample, as W
and D do. Reports SD, slope and r on regions with mean normalized count >= 10,
and the fraction of D'-selected adult-higher regions (> 2-fold) with a positive
null ratio. Also the baseline fraction of positive ratios over all expressed
regions. Output: results/age_null_w.tsv
"""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
DPA = Path('/data2/rs_256/workdir/DPA/MeCP2')


def lr(n, a, b):
    return np.log2(n[a].mean(1) + 1) - np.log2(n[b].mean(1) + 1)


def stats(x, d, expr, label, g, kind):
    pick = expr & (d > 1)
    return dict(genotype=g, kind=kind, ratio=label, n_expr=int(expr.sum()), sd=float(x[expr].std()),
                frac_positive_all=float((x[expr] > 0).mean()),
                slope_on_D=float(np.polyfit(d[expr], x[expr], 1)[0]), r_with_D=float(np.corrcoef(d[expr], x[expr])[0, 1]),
                n_D_adult_gt2fold=int(pick.sum()), frac_positive_at_D_adult_gt2fold=float((x[pick] > 0).mean()))


def main():
    smp = pd.read_csv(HERE / 'results/age_samples.tsv', sep='\t')
    rows = []
    for g in ['ctrl', 'mut']:
        s = smp[smp.genotype == g]
        n = pd.read_csv(DPA / f'MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_normalized_counts.csv')
        expr = n[s.column.tolist()].mean(1) >= 10
        r17 = s.loc[s.run == 250917, 'column'].tolist()
        r26 = s.loc[s.run == 260226, 'column'].tolist()
        ad404 = s.loc[(s.run == 260404) & (s.age == 'adult'), 'column'].tolist()
        yg404 = s.loc[(s.run == 260404) & (s.age == 'young'), 'column'].tolist()
        # Observed W against the full D (disjoint).
        rows.append(stats(lr(n, ad404, yg404), lr(n, r17, r26), expr, 'W: 260404 adult vs 260404 P12 x2', g, 'observed'))
        for run_cols, other, run_name in [(r17, r26, '250917'), (r26, r17, '260226')]:
            for one in run_cols:
                for two in combinations([c for c in run_cols if c != one], 2):
                    used = [one, *two]
                    rest = [c for c in run_cols if c not in used]
                    if run_name == '250917':
                        d = lr(n, rest, other)
                    else:
                        d = lr(n, other, rest)
                    rows.append(stats(lr(n, [one], list(two)), d, expr, f'null {run_name}: {one} vs {two[0]}+{two[1]}', g, 'null'))
    r = pd.DataFrame(rows)
    r.to_csv(HERE / 'results/age_null_w.tsv', sep='\t', index=False)
    summ = r.groupby(['genotype', 'kind'])[['sd', 'frac_positive_all', 'slope_on_D', 'r_with_D', 'frac_positive_at_D_adult_gt2fold']].agg(['median', 'min', 'max'])
    with pd.option_context('display.width', 250, 'display.max_columns', 30):
        print(summ.round(3).to_string())
        print(r[r.kind == 'observed'].round(3).to_string(index=False))


if __name__ == '__main__':
    main()
