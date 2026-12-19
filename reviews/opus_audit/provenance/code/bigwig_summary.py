# /data2/codex/research/reviews/opus_audit/provenance/code/bigwig_summary.py
# Summarise bigWig headers: chromosome set, total covered bases, signal sum (sum of value*span),
# interval length distribution, value range. Read-only on lab files.
import sys, pyBigWig, numpy as np, datetime
def summ(path):
    bw = pyBigWig.open(path)
    h = bw.header()
    chroms = bw.chroms()
    tot_sum = 0.0; tot_bases = 0; n_int = 0; vals=[]; spans={}
    for c, L in chroms.items():
        ivs = bw.intervals(c)
        if ivs is None: continue
        a = np.array([(s, e, v) for s, e, v in ivs], dtype=float)
        if a.size == 0: continue
        span = a[:,1]-a[:,0]
        tot_sum += float((span*a[:,2]).sum()); tot_bases += int(span[a[:,2]>0].sum()); n_int += len(a)
        vals.append(a[:,2])
        u, cnt = np.unique(span[:1000], return_counts=True)
        for x,y in zip(u,cnt): spans[int(x)] = spans.get(int(x),0)+int(y)
    v = np.concatenate(vals) if vals else np.array([])
    autos = [c for c in chroms if c.replace('chr','').isdigit()]
    print(f"== {path}")
    print(f"header: {h}")
    print(f"n_chroms={len(chroms)} chroms_sample={list(chroms)[:30]}")
    print(f"autosomes={len(autos)} has_chrX={'chrX' in chroms} has_chrY={'chrY' in chroms} has_chrM={'chrM' in chroms}")
    print(f"n_intervals={n_int} covered_bases(value>0)={tot_bases} signal_sum={tot_sum:.6g}")
    if v.size:
        uv = np.unique(v[:200000])
        print(f"value min={v.min():.4g} max={v.max():.4g} median={np.median(v):.4g} distinct_first200k={len(uv)} first_values={uv[:12]}")
    print(f"span counts among first 1000 intervals per chrom: {dict(sorted(spans.items())[:10])}")
    bw.close()
print("UTC", datetime.datetime.utcnow().isoformat())
for p in sys.argv[1:]:
    summ(p)
