# research/reviews/opus_audit/astra_trans/code/sex_check.py
"""Sex of each Hi-C library from cis coverage: chrX-chrX raw contacts per chrX bin relative
to chr19-chr19 contacts per chr19 bin (about 0.5 in XY males, about 1 in XX females; X
inactivation compaction can shift it), and chrY-chrY raw contacts. Uses the cooler
bin1_offset index so only chrX, chr19 and chrY rows are read."""
import numpy as np, h5py
BASE = '/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb'
print('library\tX_per_bin_over_chr19_per_bin\tchrY_cis_contacts\tchrY_cis_per_million')
for age in ['P13', 'adult']:
    for g in ['ctrl', 'mut']:
        for r in (1, 2, 3):
            with h5py.File(f'{BASE}/{age}/{g}_M{r}.100kb.cool', 'r') as h:
                names = [x.decode() for x in h['chroms/name'][:]]
                co = h['indexes/chrom_offset'][:]; bo = h['indexes/bin1_offset'][:]
                out = {}
                for c in ['chrX', 'chr19', 'chrY']:
                    k = names.index(c); lo, hi = co[k], co[k + 1]
                    b2 = h['pixels/bin2_id'][bo[lo]:bo[hi]]; cnt = h['pixels/count'][bo[lo]:bo[hi]]
                    out[c] = (cnt[(b2 >= lo) & (b2 < hi)].sum(), hi - lo)
                ratio = (out['chrX'][0] / out['chrX'][1]) / (out['chr19'][0] / out['chr19'][1])
                print(f"{age}_{g}_M{r}\t{ratio:.3f}\t{out['chrY'][0]}\t{1e6 * out['chrY'][0] / h.attrs['sum']:.1f}")
