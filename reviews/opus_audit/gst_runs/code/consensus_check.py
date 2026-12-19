# research/reviews/opus_audit/gst_runs/code/consensus_check.py
"""Can the current peak files reproduce the region sets of the Feb and Aug tables?

DiffBind's default consensus (dba.count with peaks=NULL) is the union of all
sample peaks, merged where they overlap, retaining merged regions supported by
at least minOverlap samples (default 2). This script rebuilds that consensus
from the peak files named in DPA/samplesheets/MeCP2_adult_Fall2025.csv
(14 libraries) for minOverlap 1..4, and also for the 7-library subsets, and
compares with the 36,804 Aug regions (exact coordinates) and the 202,650 Feb
401-bp windows (window centres inside consensus regions).
Output: results/consensus_check.tsv, log on stdout.
"""
from pathlib import Path
import time
import numpy as np
import pandas as pd
import bioframe as bf

OUT = Path(__file__).resolve().parents[1] / 'results'
SHEET = Path('/data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv')
AUG = Path('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt')
FEB = Path('/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt')


def read_peaks(path):
    d = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2], names=['chrom', 'start', 'end'])
    return bf.merge(d)[['chrom', 'start', 'end']]


def consensus(peaks, min_overlap):
    allp = pd.concat([p.assign(sample=i) for i, p in enumerate(peaks)], ignore_index=True)
    merged = bf.merge(allp[['chrom', 'start', 'end']])
    ov = bf.overlap(merged, allp, how='inner', suffixes=('', '_p'))
    n = ov.groupby(['chrom', 'start', 'end'])['sample_p'].nunique().rename('n').reset_index()
    return n[n.n >= min_overlap].reset_index(drop=True)


def main():
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'start')
    sheet = pd.read_csv(SHEET, encoding='utf-8-sig')
    peaks = [read_peaks(p) for p in sheet.Peaks]
    aug = pd.read_csv(AUG, sep='\t')
    # Aug start is 1-based (GRanges); consensus from BED is 0-based half-open.
    aug_bed = aug[['seqnames', 'start', 'end']].rename(columns={'seqnames': 'chrom'}).assign(start=lambda x: x.start - 1)
    feb = pd.read_csv(FEB, sep='\t', usecols=['seqnames', 'start', 'end'])
    feb_c = feb.rename(columns={'seqnames': 'chrom'}).assign(start=lambda x: (x.start + x.end) // 2 - 1, end=lambda x: (x.start + x.end) // 2)
    rows = []
    sets = {'all14': list(range(14)),
            'P90_2v2': [i for i, f in enumerate(sheet.Factor) if f == 'MeCP2_P90'],
            '250917_5v5': [i for i, f in enumerate(sheet.Factor) if f == 'MeCP2_adult']}
    for label, idx in sets.items():
        for mo in [1, 2, 3, 4]:
            c = consensus([peaks[i] for i in idx], mo)
            key_c = set(zip(c.chrom, c.start, c.end))
            key_a = set(zip(aug_bed.chrom, aug_bed.start, aug_bed.end))
            exact = len(key_c & key_a)
            feb_in = bf.count_overlaps(feb_c, c)['count'].gt(0).sum()
            rows.append(dict(samples=label, n_samples=len(idx), minOverlap=mo, n_regions=len(c),
                             exact_match_aug=exact, aug_regions=len(aug_bed), feb_centres_inside=int(feb_in),
                             feb_windows=len(feb)))
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / 'consensus_check.tsv', sep='\t', index=False)
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'done')


if __name__ == '__main__':
    main()
