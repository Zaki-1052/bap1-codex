import pyBigWig, sys, numpy as np
for p in sys.argv[1:]:
    bw = pyBigWig.open(p)
    iv = bw.intervals("chr14", 31243400, 31267400)
    print(p.split('/')[-1], 'n_intervals', len(iv), 'header', bw.header())
    w = np.array([e-s for s,e,v in iv]); v = np.array([x for _,_,x in iv])
    print(' widths: min', w.min(), 'median', np.median(w), 'max', w.max())
    nz = np.unique(np.round(v[v>0],6))
    print(' smallest distinct nonzero values', nz[:8], 'count distinct', len(nz))
    print(' first intervals', iv[:6])
