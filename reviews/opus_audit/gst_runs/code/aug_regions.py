# research/reviews/opus_audit/gst_runs/code/aug_regions.py
"""Where do the 36,804 Aug regions come from?

Tests whether they are (a) contained in the all-14 default consensus, (b) the
union of the two lab consensus BEDs in blklist_subtract/subtracted_bedfiles
(P90_MeCP2_consensus.bed, adult_MeCP2_consensus_v2.bed), merged, or (c) a
DiffBind-style consensus of per-sample peaks after a width or score filter.
Output: results/aug_region_origin.tsv and stdout.
"""
from pathlib import Path
import time
import pandas as pd
import bioframe as bf

OUT = Path(__file__).resolve().parents[1] / 'results'
PK = Path('/data/rs_256/workdir/blklist_subtract/subtracted_bedfiles')
SHEET = Path('/data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv')
AUG = Path('/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt')


def bed(path, cols=(0, 1, 2), names=('chrom', 'start', 'end')):
    return pd.read_csv(path, sep='\t', header=None, usecols=list(cols), names=list(names))


def keyset(d):
    return set(zip(d.chrom, d.start, d.end))


def consensus(peaks, mo):
    allp = pd.concat([p.assign(sample=i) for i, p in enumerate(peaks)], ignore_index=True)
    merged = bf.merge(allp[['chrom', 'start', 'end']])
    ov = bf.overlap(merged, allp, how='inner', suffixes=('', '_p'))
    n = ov.groupby(['chrom', 'start', 'end'])['sample_p'].nunique().rename('n').reset_index()
    return n[n.n >= mo][['chrom', 'start', 'end']].reset_index(drop=True)


def report(label, c, aug):
    ka, kc = keyset(aug), keyset(c)
    exact = len(ka & kc)
    # starts-only match allowing 1-based shift
    kc1 = set(zip(c.chrom, c.start + 1, c.end))
    contained = bf.overlap(aug, c, how='inner', suffixes=('', '_c'))
    cont = ((contained.start >= contained.start_c) & (contained.end <= contained.end_c)).groupby(
        [contained.chrom, contained.start, contained.end]).any().sum()
    anyov = bf.count_overlaps(aug, c)['count'].gt(0).sum()
    r = dict(candidate=label, n_regions=len(c), exact=exact, exact_shift1=len(ka & kc1),
             aug_overlapping=int(anyov), aug_contained=int(cont), aug_n=len(aug))
    print(r, flush=True)
    return r


def main():
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'start')
    aug = pd.read_csv(AUG, sep='\t').rename(columns={'seqnames': 'chrom'})
    aug = aug[['chrom', 'start', 'end']].assign(start=lambda x: x.start - 1)
    rows = []
    sheet = pd.read_csv(SHEET, encoding='utf-8-sig')
    raw = [pd.read_csv(p, sep='\t', header=None, names=['chrom', 'start', 'end', 'name', 'score', 'strand', 'fe', 'p', 'q']) for p in sheet.Peaks]
    rows.append(report('all14 default consensus minOverlap2', consensus([bf.merge(r[['chrom', 'start', 'end']]) for r in raw], 2), aug))
    p90 = bed(PK / 'P90_MeCP2_consensus.bed'); ad = bed(PK / 'adult_MeCP2_consensus_v2.bed')
    rows.append(report('P90_MeCP2_consensus.bed', bf.merge(p90)[['chrom', 'start', 'end']], aug))
    rows.append(report('adult_MeCP2_consensus_v2.bed', bf.merge(ad)[['chrom', 'start', 'end']], aug))
    rows.append(report('union of the two lab consensus BEDs, merged', bf.merge(pd.concat([p90, ad]))[['chrom', 'start', 'end']], aug))
    # Score / q filters on per-sample peaks, then default consensus.
    for col, thr in [('q', 2), ('q', 3), ('fe', 3), ('fe', 4)]:
        f = [bf.merge(r.loc[r[col] >= thr, ['chrom', 'start', 'end']]) for r in raw]
        for mo in [2, 3]:
            rows.append(report(f'per-sample {col}>={thr}, consensus minOverlap{mo}', consensus(f, mo), aug))
    pd.DataFrame(rows).to_csv(OUT / 'aug_region_origin.tsv', sep='\t', index=False)
    # Describe the consensus BED files themselves.
    for name, d in [('P90', p90), ('adult_v2', ad)]:
        w = d.end - d.start
        print(name, 'rows', len(d), 'width median', int(w.median()), 'max', int(w.max()))
    print(time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), 'done')


if __name__ == '__main__':
    main()
