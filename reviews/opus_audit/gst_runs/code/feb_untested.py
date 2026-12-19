# research/reviews/opus_audit/gst_runs/code/feb_untested.py
"""Profile Feb calls that fall outside every Aug region (the Aug count filter
removed their consensus region). Compares Conc, |Fold| and FDR of Feb calls
tested vs not tested in Aug, autosomes. Output: results/feb_calls_by_aug_status.tsv."""
from pathlib import Path
import pandas as pd, numpy as np, bioframe as bf
OUT = Path(__file__).resolve().parents[1] / 'results'
AUTO = [f'chr{i}' for i in range(1, 20)]
feb = pd.read_csv('/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt', sep='\t', low_memory=False,
                  usecols=['seqnames','start','end','Conc','Conc_ctrl','Conc_mut','Fold','FDR','annotation']).rename(columns={'seqnames':'chrom'})
aug = pd.read_csv('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt', sep='\t').rename(columns={'seqnames':'chrom'})
feb = feb[feb.chrom.isin(AUTO)].copy(); feb['start'] -= 1
aug = aug[aug.chrom.isin(AUTO)].copy(); aug['start'] -= 1
feb['in_aug'] = bf.count_overlaps(feb, aug[['chrom','start','end']])['count'].values > 0
feb['call'] = np.where(feb.FDR < .05, np.sign(feb.Fold), 0)
feb['ann'] = feb.annotation.str.replace(r' \(.*', '', regex=True)
rows = []
for c, g in feb[feb.call != 0].groupby(['call', 'in_aug']):
    rows.append(dict(feb_call='up' if c[0] > 0 else 'down', tested_in_aug=c[1], n=len(g),
                     median_Conc=g.Conc.median(), median_Conc_ctrl=g.Conc_ctrl.median(), median_Conc_mut=g.Conc_mut.median(),
                     median_abs_Fold=g.Fold.abs().median(), median_FDR=g.FDR.median(),
                     pct_promoter=100 * g.ann.str.startswith('Promoter').mean(), pct_distal=100 * g.ann.eq('Distal Intergenic').mean()))
r = pd.DataFrame(rows); print(r.round(3).to_string(index=False)); r.to_csv(OUT / 'feb_calls_by_aug_status.tsv', sep='\t', index=False)
allw = feb.groupby('in_aug').Conc.describe(); print(allw.round(3).to_string())
