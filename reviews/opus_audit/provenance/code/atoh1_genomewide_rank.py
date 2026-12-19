# /data2/codex/research/reviews/opus_audit/provenance/code/atoh1_genomewide_rank.py
# Question: is the IgG signal at the Atoh1 3' region (mm10 chr6:64,733,500-64,735,000, the lab's
# Math1-Cre artifact window) explained by ordinary chromatin/accessibility bias, or is it an outlier
# consistent with extra DNA copies (the Math1-Cre transgene contains Atoh1 enhancer sequence)?
# Method: 500 bp autosomal bins (exact sums). For each track, enrichment = bin sum / mean autosomal bin sum.
# Report (a) the Atoh1 window enrichment and its genome-wide rank; (b) the distribution of enrichment at the
# 500 strongest SUZ12 bins (normal-development SUZ12 CUT&RUN, a Polycomb-CGI reference) excluding Atoh1.
# Read-only on lab files.
import sys, pyBigWig, numpy as np, datetime
B = 500
AUTOS = [f"chr{i}" for i in range(1, 20)]
ATOH = ("chr6", 64733500, 64735000)
def binsums(path):
    # Exact per-500 bp sums from the stored intervals (value * overlap length), via numpy.
    bw = pyBigWig.open(path); out = {}
    for c in AUTOS:
        L = bw.chroms()[c]; n = L // B
        ivs = bw.intervals(c)
        v = np.zeros(n + 2, dtype=float)
        if ivs:
            a = np.array(ivs, dtype=float)
            s, e, val = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
            # base-level cumulative signal evaluated at bin edges
            edges = np.arange(0, (n + 1) * B + 1, B, dtype=np.int64)
            # cumulative signal up to position x = sum over intervals of val * clip(x - s, 0, e - s)
            order = np.argsort(s); s, e, val = s[order], e[order], val[order]
            cum_full = np.concatenate([[0.0], np.cumsum(val * (e - s))])
            # For each edge x: intervals fully before x contribute fully; the (at most one) interval
            # containing x contributes partially (bigWig intervals do not overlap).
            k = np.searchsorted(e, edges, side="right")  # number of intervals ending <= x
            part = np.zeros(len(edges))
            has = k < len(s)
            kk = k[has]
            part[has] = np.where(s[kk] < edges[has], val[kk] * (edges[has] - s[kk]), 0.0)
            C = cum_full[k] + part
            v = np.diff(C)
        out[c] = v[:n]
    bw.close(); return out
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
ref = sys.argv[1]; tracks = sys.argv[2:]
R = binsums(ref)
allref = np.concatenate([R[c] for c in AUTOS])
offs = np.cumsum([0] + [len(R[c]) for c in AUTOS])[:-1]
idx_atoh = [offs[AUTOS.index("chr6")] + s // B for s in range(ATOH[1], ATOH[2], B)]
order = np.argsort(-allref)
top = [i for i in order[:600] if i not in idx_atoh][:500]
print(f"reference={ref}; Atoh1 bins rank in reference: {[int(np.where(order==i)[0][0])+1 for i in idx_atoh]} of {len(allref)}")
print("track\tatoh1_enrich\tatoh1_rank_genomewide\tn_bins\tSUZ12top500_median_enrich\tSUZ12top500_p95\tSUZ12top500_max\tatoh1_vs_top500_median")
for t in tracks:
    T = binsums(t); a = np.concatenate([T[c] for c in AUTOS]); m = a.mean()
    e = a / m
    at = a[idx_atoh].sum() / (m * len(idx_atoh))
    rank = int((a > a[idx_atoh].mean()).sum()) + 1
    te = e[top]
    print(f"{t.split('/')[-1]}\t{at:.2f}\t{rank}\t{len(a)}\t{np.median(te):.2f}\t{np.percentile(te,95):.2f}\t{te.max():.2f}\t{at/np.median(te):.1f}")
