# research/reviews/opus_audit/rederive_offsets_background/verify/code/v_f3_identity.py
"""Verifier check of finding F3 (plotted-track identity), by a method different from the auditor's
(the auditor correlated 1 kb chr19 profiles). Here, at 50 bp resolution on one chromosome:
  - track bin value = mean of per-base bigWig values (pyBigWig.values), NaN -> 0
  - library bin value = number of fragments (public realigned parquets) overlapping the bin
Fingerprints for each (plotted track, public library):
  r_sqrt   Pearson r of sqrt(values) over bins nonzero in either
  zt_cov   fraction of bins where the track is exactly 0 but the library has >=1 fragment
  cov_zt   fraction of library-covered bins where the track is exactly 0
Sampling noise at 50 bp is library specific, so the source library should stand out sharply.
Fragments: all MAPQ ('all') and MAPQ>=30 with (ch,left,span) duplicates collapsed ('q30u').
Usage: python v_f3_identity.py MARK CHROM OUT.tsv"""
import sys, time
import numpy as np, pandas as pd, pyBigWig, pyarrow.parquet as pq, pyarrow.compute as pc
BIN = 50
mark, chrom, out = sys.argv[1], sys.argv[2], sys.argv[3]
chn = int(chrom[3:])
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
META = META[META.public_name.str.startswith(f"{mark}Late")].set_index("public_name")
if mark == "H3K27me3":
    fragdir = "/data2/codex/work/retained/opus/fragments_me3_adult"
    tracks = [f"H3K27me3{g}{i}.bw" for g in ("ctrl", "mut") for i in range(1, 5)]
else:
    fragdir = "/data2/codex/work/retained/fragments"
    n = 6 if mark == "H2AK119ub" else 5
    tracks = [f"{mark}{g}{i}.bw" for g in ("Ctrl", "Mut") for i in range(1, n + 1)]
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), mark, chrom, flush=True)

def track_bins(f):
    bw = pyBigWig.open(f"/data/rs_256/genomewide_plots/{f}")
    L = bw.chroms(chrom)
    v = bw.values(chrom, 0, L, numpy=True)
    v = np.nan_to_num(v, nan=0.0).astype(np.float64)
    nb = L // BIN
    return v[: nb * BIN].reshape(nb, BIN).mean(axis=1), nb

def lib_bins(run, nb, mode):
    t = pq.read_table(f"{fragdir}/{run}.parquet", columns=["ch", "left", "span", "mapq"],
                      filters=[("ch", "=", chn)]).to_pandas()
    if mode == "q30u":
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    s = t.left.to_numpy(np.int64) // BIN
    e = (t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) - 1) // BIN
    keep = s < nb
    s, e = s[keep], np.minimum(e[keep], nb - 1)
    d = np.zeros(nb + 1, np.int64)
    np.add.at(d, s, 1); np.add.at(d, e + 1, -1)
    return np.cumsum(d[:-1]).astype(np.float64)

T = {}
nb = None
for f in tracks:
    T[f], nb_f = track_bins(f)
    nb = nb_f if nb is None else min(nb, nb_f)
libs = META.sort_values("number").index.tolist()
rows = []
for mode in ("all", "q30u"):
    for lib in libs:
        c = lib_bins(META.loc[lib, "run_accession"], nb, mode)
        for f in tracks:
            t = T[f][:nb]
            nz = (t > 0) | (c > 0)
            r = np.corrcoef(np.sqrt(t[nz]), np.sqrt(c[nz]))[0, 1]
            zt = t == 0
            rows.append({"mark": mark, "chrom": chrom, "mode": mode, "track": f, "library": lib,
                         "run": META.loc[lib, "run_accession"], "date": META.loc[lib, "collection_date"],
                         "r_sqrt": r, "zt_cov": float((zt & (c > 0)).sum() / max(zt.sum(), 1)),
                         "cov_zt": float((zt & (c > 0)).sum() / max((c > 0).sum(), 1)), "n_bins_nz": int(nz.sum())})
        print(mode, lib, "done", time.strftime("%H:%M:%S", time.gmtime()), flush=True)
D = pd.DataFrame(rows)
D.to_csv(out, sep="\t", index=False)
for mode in ("all", "q30u"):
    for metric in ("r_sqrt", "cov_zt"):
        P = D[D["mode"] == mode].pivot(index="track", columns="library", values=metric).loc[tracks, libs]
        print(f"\n== {mode} {metric} ==")
        print(P.round(3).to_string())
        best = P.idxmax(axis=1) if metric == "r_sqrt" else P.idxmin(axis=1)
        print("best match per track:", dict(best))
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
