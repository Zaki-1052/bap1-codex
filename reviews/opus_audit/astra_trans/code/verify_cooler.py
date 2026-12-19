# research/reviews/opus_audit/astra_trans/code/verify_cooler.py
"""Cross-check of counts.py against the cooler library (lab 'cooler' conda env,
read-only use). For selected libraries and chromosome pairs, fetch the balanced
and raw trans blocks with cooler.Cooler.matrix, apply the primary mask and
compare block totals T_ab, per-bin marginals R_i^b and panel-weighted observed
O_ab with the values stored by counts.py.

Usage: python verify_cooler.py <countsdir>
"""
import sys
from pathlib import Path
# /dev/shm is read-only in this sandbox; cooler creates a multiprocess Lock at import.
# Replace it with a threading lock (no parallel map is used here).
import threading, multiprocess
multiprocess.Lock = threading.Lock
import numpy as np, cooler

BASE = Path('/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb')
AUTO = [f'chr{i}' for i in range(1, 20)]
cdir = Path(sys.argv[1])
d = np.load(cdir / 'design.npz')
valid = d['mask__merged']; chrom = d['chrom']; f = d['panel__enh']
vidx = np.cumsum(valid) - 1
worst = 0.0
for lib, pairs in [('adult_ctrl_M1', [('chr1', 'chr2'), ('chr11', 'chr7'), ('chr19', 'chr3')]),
                   ('P13_mut_M2', [('chr1', 'chr2'), ('chr4', 'chr17')])]:
    age, g, r = lib.split('_')
    clr = cooler.Cooler(str(BASE / age / f'{g}_{r}.100kb.cool'))
    z = np.load(cdir / f'{lib}.npz')
    bins = clr.bins()[:]
    for a, b in pairs:
        ia = np.flatnonzero((chrom == a)); ib = np.flatnonzero((chrom == b))
        assert (bins.chrom.iloc[ia] == a).all() and (bins.chrom.iloc[ib] == b).all()
        for kind, bal in [('raw', False), ('bal', True)]:
            m = clr.matrix(balance=bal).fetch(a, b)
            m = np.nan_to_num(m)
            va = valid[ia]; vb = valid[ib]
            sub = m[np.ix_(va, vb)]
            T = sub.sum()
            R = z[f'merged__R_{kind}']
            Ta = R[vidx[ia[va]], AUTO.index(b)].sum()
            Rrow = R[vidx[ia[va]], AUTO.index(b)]
            O = (f[ia[va]][:, None] * sub * f[ib[vb]][None, :]).sum()
            Ob = z[f'merged__O_{kind}__enh__enh'][AUTO.index(a), AUTO.index(b)]
            rel = max(abs(T - Ta) / T, np.max(np.abs(sub.sum(1) - Rrow) / np.maximum(sub.sum(1), 1e-12)),
                      abs(O - Ob) / max(O, 1e-12))
            worst = max(worst, rel)
            print(lib, a, b, kind, 'T cooler', round(T, 4), 'T counts', round(Ta, 4), 'O cooler', round(O, 4),
                  'O counts', round(Ob, 4), 'max rel diff', f'{rel:.2e}', flush=True)
print('worst relative difference', worst)
assert worst < 1e-9
