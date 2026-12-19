# research/reviews/opus_audit/offset_marks/verify/code/me3_identity.py
"""Which public adult H3K27me3 library underlies each plotted track /data/rs_256/genomewide_plots/H3K27me3{ctrl,mut}N.bw?

Different evidence from the auditor's (who used correlations of centred log coverage at 5 kb):
containment of each track's nonzero 50 bp bins in the bins covered by each library's fragments.
A track built from library L can only be nonzero where L has reads, so containment(track, L) should be ~1 for
the source library and lower for others. Fragments: all MAPQ, no deduplication (the lab base counts all reads).
Also reports the same statistic on 'sparse' bins (nonzero in at most 2 of the 4 tracks of that genotype),
where shared high-coverage domains do not dilute the contrast, and nonzero-bin counts as a depth fingerprint.
Usage: python me3_identity.py CHROM OUT.tsv"""
import sys, time
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyBigWig

BIN = 50
CHROM, OUT = sys.argv[1], sys.argv[2]
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FR = {"SRR37101551": "/data2/codex/work/retained/polycomb/fragments/SRR37101551.parquet"}
for s in ["SRR37101543", "SRR37101544", "SRR37101545", "SRR37101546", "SRR37101547", "SRR37101548", "SRR37101550"]:
    FR[s] = f"/data2/codex/work/retained/opus/fragments_me3_adult/{s}.parquet"
meta = pd.read_csv(META, sep="\t", dtype=str).set_index("run_accession")


def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)


L = pyBigWig.open("/data/rs_256/genomewide_plots/H3K27me3ctrl1.bw").chroms(CHROM)
n = L // BIN + 1
T = {}
for g in ("ctrl", "mut"):
    for i in range(1, 5):
        bw = pyBigWig.open(f"/data/rs_256/genomewide_plots/H3K27me3{g}{i}.bw")
        a = np.array(bw.intervals(CHROM), dtype=np.float64)
        s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
        nz = np.zeros(n, bool)
        for s0, e0 in zip(s[v > 0], e[v > 0]):
            nz[s0 // BIN:(e0 + BIN - 1) // BIN] = True
        T[f"H3K27me3{g}{i}"] = nz
chnum = int(CHROM[3:])
F, nfrag = {}, {}
for srr, p in FR.items():
    t = pq.read_table(p, columns=["ch", "left", "span"], filters=[("ch", "=", chnum)]).to_pandas()
    lo = t.left.to_numpy(np.int64) // BIN
    hi = (t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) - 1) // BIN
    d = np.zeros(n + 1, np.int64)
    np.add.at(d, np.minimum(lo, n), 1)
    np.add.at(d, np.minimum(hi + 1, n), -1)
    name = meta.loc[srr, "public_name"]
    F[name] = np.cumsum(d)[:n] > 0
    nfrag[name] = len(t)
    log(srr, name, "fragments", len(t))
rows = []
for g, G in (("ctrl", "Ctrl"), ("mut", "Mut")):
    tk = [k for k in T if f"me3{g}" in k]
    sparse = np.sum([T[k] for k in tk], axis=0) <= 2
    for k in tk:
        for lib in [f"H3K27me3Late{G}{i}" for i in range(1, 5)]:
            t, f = T[k], F[lib]
            rows.append(dict(chrom=CHROM, track=k, library=lib, track_nonzero_bins=int(t.sum()), library_covered_bins=int(f.sum()),
                             library_fragments=nfrag[lib], containment=(t & f).sum() / t.sum(),
                             containment_sparse=(t & f & sparse).sum() / max((t & sparse).sum(), 1),
                             jaccard=(t & f).sum() / (t | f).sum()))
R = pd.DataFrame(rows)
R.to_csv(OUT, sep="\t", index=False)
pd.set_option("display.width", 250)
print(R.round(4).to_string(index=False))
best = R.loc[R.groupby("track").containment_sparse.idxmax(), ["track", "library", "containment_sparse"]]
second = R.groupby("track").containment_sparse.apply(lambda x: np.sort(x.values)[-2])
best["second_best"] = best.track.map(second)
print(best.to_string(index=False))
