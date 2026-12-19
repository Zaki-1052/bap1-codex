# research/reviews/opus_audit/gst_runs/code/aug_regions_filter.py
"""Third test of Aug region origin. DiffBind keeps BED starts unchanged (no
0->1 conversion), so compare Aug start with the BED start directly. Build the
consensus with small merge gaps (DiffBind treats intervals as closed), then
ask what distinguishes consensus regions kept in Aug: width, number of
supporting samples, per-region maximum peak score. stdout + results/aug_filter_profile.tsv."""
from pathlib import Path
import pandas as pd, numpy as np, bioframe as bf
OUT = Path(__file__).resolve().parents[1] / 'results'
SHEET = Path('/data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv')
AUG = Path('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt')
aug = pd.read_csv(AUG, sep='\t').rename(columns={'seqnames': 'chrom'})
ka = set(zip(aug.chrom, aug.start, aug.end))
sheet = pd.read_csv(SHEET, encoding='utf-8-sig')
raw = [pd.read_csv(p, sep='\t', header=None, usecols=[0,1,2,6,8], names=['chrom','start','end','fe','q']) for p in sheet.Peaks]
def cons(d):
    allp = pd.concat([r.assign(sample=i) for i, r in enumerate(raw)], ignore_index=True)
    m = bf.merge(allp[['chrom','start','end']], min_dist=d)
    ov = bf.overlap(m, allp, how='inner', suffixes=('','_p'))
    g = ov.groupby(['chrom','start','end'])
    return pd.DataFrame({'n': g['sample_p'].nunique(), 'max_fe': g['fe_p'].max(), 'max_q': g['q_p'].max(),
                         'n_peaks': g.size()}).reset_index()
for d in [0, 1, 2, 50, 100]:
    c = cons(d)
    c['in_aug'] = [k in ka for k in zip(c.chrom, c.start, c.end)]
    print(f'gap {d}: regions {len(c)}, minOverlap2 {int((c.n>=2).sum())}, exact matches {int(c.in_aug.sum())} of {len(aug)}', flush=True)
    if d == 1:
        c['width'] = c.end - c.start
        prof = c[c.n >= 2].groupby('in_aug')[['width','n','max_fe','max_q','n_peaks']].describe().T
        print(prof.to_string())
        prof.to_csv(OUT / 'aug_filter_profile.tsv', sep='\t')
        x = c[c.n >= 2]
        for col, thr in [('width', 1000), ('width', 800), ('n', 7), ('n', 10), ('n', 14)]:
            sel = x[col] >= thr
            print(f'  rule {col}>={thr}: kept {int(sel.sum())}, of which in Aug {int((sel & x.in_aug).sum())}; Aug regions outside rule {int((~sel & x.in_aug).sum())}')
