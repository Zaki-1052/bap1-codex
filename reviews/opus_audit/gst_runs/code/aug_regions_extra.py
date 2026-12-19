# research/reviews/opus_audit/gst_runs/code/aug_regions_extra.py
"""Second test of Aug region origin: per-sample peaks extended or merged by a
distance before the DiffBind-style consensus. Reports exact coordinate matches
and how the Aug edges relate to the default consensus. stdout only."""
from pathlib import Path
import pandas as pd, numpy as np, bioframe as bf
SHEET = Path('/data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv')
AUG = Path('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt')
aug = pd.read_csv(AUG, sep='\t').rename(columns={'seqnames': 'chrom'})[['chrom','start','end']]
aug0 = aug.assign(start=aug.start-1)
sheet = pd.read_csv(SHEET, encoding='utf-8-sig')
raw = [pd.read_csv(p, sep='\t', header=None, usecols=[0,1,2], names=['chrom','start','end']) for p in sheet.Peaks]
ka = set(zip(aug0.chrom, aug0.start, aug0.end)); ka1 = set(zip(aug.chrom, aug.start, aug.end))
def cons(peaks, mo, d=0):
    allp = pd.concat([bf.merge(p, min_dist=d)[['chrom','start','end']].assign(sample=i) for i,p in enumerate(peaks)], ignore_index=True)
    m = bf.merge(allp[['chrom','start','end']], min_dist=d)
    ov = bf.overlap(m, allp, how='inner', suffixes=('','_p'))
    n = ov.groupby(['chrom','start','end'])['sample_p'].nunique().rename('n').reset_index()
    return n[n.n>=mo]
base = cons(raw, 2)
print('default consensus width median', int((base.end-base.start).median()), 'Aug width median', int((aug.end-aug.start+1).median()))
for d in [100, 250, 500, 1000]:
    for mo in [2, 3, 4, 5, 7]:
        c = cons(raw, mo, d)
        kc = set(zip(c.chrom, c.start, c.end))
        print(f'merge distance {d} minOverlap {mo}: regions {len(c)}, exact {len(ka & kc)}, exact(1-based start) {len(ka1 & kc)}', flush=True)
