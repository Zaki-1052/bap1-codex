# research/reviews/opus_audit/astra_trans/code/bap1_hic_genotype.py
"""Genotype-label check for the 12 Hi-C libraries behind the 100 kb maps.

The floxed Bap1 allele removes exons 6-12 (0-based chr14:31253575-31257288,
the exon5->exon13 skipped interval documented in investigations/rna). In a
cerebellum where most nuclei are recombined granule cells, Hi-C read coverage
over the floxed span should fall in mutants. For each 5 kb source cooler (the
inputs that were coarsened to 100 kb) we take raw local coverage (row sums of
the cis matrix within chr14:29.25-33.25 Mb, diagonal counted once) in the two
5 kb bins overlapping the deletion and divide by the median of 5 kb bins
50-500 kb away. The deletion covers 1.4 kb and 2.3 kb of the two bins.

Also reports chimeric trans contacts between the Atoh1 enhancer bins
(chr6:64.725-64.735 Mb) and the Math1-Cre insertion site
(chr8:49.66-49.835 Mb), expected only in Cre-transgene carriers.
Usage: python bap1_hic_genotype.py  (lab 'cooler' env, read-only)
"""
# /dev/shm is read-only in this sandbox; cooler creates a multiprocess Lock at import.
# Replace it with a threading lock (no parallel map is used here).
import threading, multiprocess
multiprocess.Lock = threading.Lock
import numpy as np, cooler

SRC = {**{f'adult_{g}_M{r}': f'/data2/rs_256/hic/cool/adult_reps/{g}_M{r}.5000.raw.cool' for g in ['ctrl', 'mut'] for r in (1, 2, 3)},
       **{f'P13_{g}_M{r}': f'/data2/rs_256/hic/cool/P13/reps/{g}_M{r}_merged.5000.cool' for g in ['ctrl', 'mut'] for r in (1, 2, 3)}}
DEL = (31253575, 31257288)
REGION = ('chr14', 29_250_000, 33_250_000)
print('library\tdel_bin1_ratio\tdel_bin2_ratio\tdel_mean_ratio\tcre_chimera_pairs\tatoh1_x_chr8_median_bg')
for lib, path in SRC.items():
    clr = cooler.Cooler(path)
    assert clr.binsize == 5000
    m = clr.matrix(balance=False).fetch(f'{REGION[0]}:{REGION[1]}-{REGION[2]}')
    cov = m.sum(1)  # symmetric dense matrix: row sum = local coverage, diagonal once
    starts = np.arange(REGION[1], REGION[2], 5000)
    dbins = np.flatnonzero((starts < DEL[1]) & (starts + 5000 > DEL[0]))
    mid = DEL[0]
    dist = np.abs(starts + 2500 - mid)
    bg = cov[(dist > 50_000) & (dist < 500_000)]
    bgmed = np.median(bg[bg > 0])
    r = cov[dbins] / bgmed
    # Cre transgene chimeras
    t = clr.matrix(balance=False).fetch('chr6:64725000-64735000', 'chr8:49660000-49835000')
    t_bg = clr.matrix(balance=False).fetch('chr6:64725000-64735000', 'chr8:45000000-49000000')
    print(f'{lib}\t{r[0]:.3f}\t{r[1]:.3f}\t{r.mean():.3f}\t{int(t.sum())}\t{np.median(t_bg.sum(0)):.2f}', flush=True)
