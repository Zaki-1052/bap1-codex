# research/reviews/opus_audit/gst_runs/code/age_table_summary.py
"""Direction and call counts of the lab's age contrasts, oriented adult minus
young. Output: results/age_table_summary.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
OUT = Path(__file__).resolve().parents[1] / 'results'
AUTO = [f'chr{i}' for i in range(1, 20)]
rows = []
for g in ['ctrl', 'mut']:
    d = pd.read_csv(f'/data2/rs_256/workdir/DPA/MeCP2/MeCP2_{g}_adultvsyoung/MeCP2_{g}_adultvsyoung_diffbind_results.txt', sep='\t')
    agree = (np.sign(d.Fold) == np.sign(d.Conc_adult - d.Conc_young)).mean()
    lfc = d.Fold if agree > .5 else -d.Fold
    for setname, x in [('all', d), ('autosomes', d[d.seqnames.isin(AUTO)])]:
        l = lfc[x.index]
        rows.append(dict(genotype=g, set=setname, n=len(x), fold_is_adult_minus_young=agree > .5, sign_agreement_with_Conc=agree,
                         calls=int((x.FDR < .05).sum()), adult_higher=int(((x.FDR < .05) & (l > 0)).sum()),
                         young_higher=int(((x.FDR < .05) & (l < 0)).sum()), median_lfc_adult_minus_young=float(l.median()),
                         median_Conc_adult_minus_young=float((x.Conc_adult - x.Conc_young).median())))
r = pd.DataFrame(rows); print(r.to_string(index=False)); r.to_csv(OUT / 'age_table_summary.tsv', sep='\t', index=False)
