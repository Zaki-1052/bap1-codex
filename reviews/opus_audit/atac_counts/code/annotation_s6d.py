# research/reviews/opus_audit/atac_counts/code/annotation_s6d.py
"""Figure S6D check: ChIPseeker annotation shares of up, down and other ATAC regions in both lab runs.
Claim (manuscript line 156): "regions with increased accessibility were more likely to fall within promoters,
whereas regions with decreased accessibility were more likely to reside within intronic and intergenic regions".
Uses the lab's own annotation column (ChIPseeker, TxDb mm10 knownGene) from the two annotated workbooks.
"""
from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import fisher_exact

R = Path(__file__).resolve().parents[1] / 'results'
RUNS = {'fullpeak (text: 13,422 of 75,867)': ('/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_ATAC_annotated.xlsx', 'Output'),
        'summit (plots and 4K/4L: 11,364 of 80,061)': ('/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx', 'ATAC_all_annotated')}

def cls(a):
    a = str(a)
    for k, v in [('Promoter', 'Promoter'), ('Intron', 'Intron'), ('Exon', 'Exon'), ("5' UTR", 'UTR'), ("3' UTR", 'UTR'),
                 ('Downstream', 'Downstream'), ('Distal Intergenic', 'Distal Intergenic')]:
        if a.startswith(k): return v
    return 'other'

rows, tests = [], []
for run, (p, sh) in RUNS.items():
    d = pd.read_excel(p, sheet_name=sh)
    d['cls'] = d.annotation.map(cls)
    d['grp'] = np.where((d.FDR < .05) & (d.Fold > 0), 'up', np.where((d.FDR < .05) & (d.Fold < 0), 'down', 'not significant'))
    t = pd.crosstab(d.grp, d.cls)
    for g in t.index:
        n = t.loc[g].sum()
        for c in t.columns:
            rows.append(dict(run=run, group=g, n_group=int(n), annotation=c, count=int(t.loc[g, c]), pct=round(100*t.loc[g, c]/n, 2)))
    for g, cl in [('up', ['Promoter']), ('down', ['Intron', 'Distal Intergenic']), ('down', ['Promoter']), ('up', ['Intron', 'Distal Intergenic'])]:
        a = d[(d.grp == g)].cls.isin(cl).sum(); b = (d.grp == g).sum() - a
        c_ = d[(d.grp == 'not significant')].cls.isin(cl).sum(); e = (d.grp == 'not significant').sum() - c_
        orr, pv = fisher_exact([[a, b], [c_, e]])
        tests.append(dict(run=run, group=g, classes='+'.join(cl), in_group=f'{a}/{a+b}', pct_group=round(100*a/(a+b), 2),
                          in_not_sig=f'{c_}/{c_+e}', pct_not_sig=round(100*c_/(c_+e), 2), odds_ratio=round(orr, 3), fisher_p=pv))
pd.DataFrame(rows).to_csv(R / 's6d_annotation_shares.tsv', sep='\t', index=False)
tt = pd.DataFrame(tests); tt.to_csv(R / 's6d_tests.tsv', sep='\t', index=False)
print(pd.DataFrame(rows).pivot_table(index=['run', 'group', 'n_group'], columns='annotation', values='pct').to_string())
print(tt.to_string(index=False))
