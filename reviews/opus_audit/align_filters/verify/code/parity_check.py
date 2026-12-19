# research/reviews/opus_audit/align_filters/verify/code/parity_check.py
# Independent re-implementation (verifier) of the count-parity idea behind AF-2.
# DiffBind's normalized column = raw count x c (one constant per library under library-size
# normalization). Recover c as the largest value such that >=99.5% of positive entries are
# integer multiples of c (tolerance 1e-4 relative), then report for each run:
#   - fraction of even raw counts (all sites, and sites with raw <= 10),
#   - the ratio n(raw==1)/n(raw==2) (single mates are the only way to get odd counts under read counting),
#   - region width summary (401 bp windows imply DiffBind's summits=200 recount, which counts pairs).
# Written without reading the auditor's parity_scan.py.
import glob, sys, os, datetime
import numpy as np, pandas as pd

def stamp(*a):
    print(datetime.datetime.now(datetime.timezone.utc).strftime("[%Y-%m-%d %H:%M:%S UTC]"), *a, flush=True)

def unit(v):
    v = np.sort(v[v > 0])
    if len(v) == 0:
        return np.nan, 0.0
    vmin = v[0]
    for k in range(1, 9):  # candidate c = vmin / k, prefer the largest c that fits
        c = vmin / k
        r = v / c
        frac = np.mean(np.abs(r - np.round(r)) < 1e-4 * np.maximum(1, r))
        if frac >= 0.995:
            return c, frac
    return np.nan, 0.0

rows = []
files = sorted(glob.glob("/data2/rs_256/workdir/DPA/**/*_normalized_counts.csv", recursive=True))
stamp("tables", len(files))
for f in files:
    d = pd.read_csv(f)
    libs = [c for c in d.columns if c not in ("Unnamed: 0", "", "seqnames", "start", "end", "width", "strand")]
    libs = [c for c in libs if pd.api.types.is_numeric_dtype(d[c])]
    w = (d["end"] - d["start"] + 1) if "width" not in d else d["width"]
    ev, ev10, r12, fits = [], [], [], []
    for c in libs:
        u, fr = unit(d[c].to_numpy(float))
        fits.append(fr)
        if not np.isfinite(u):
            continue
        raw = np.round(d[c].to_numpy(float) / u).astype(np.int64)
        pos = raw[raw > 0]
        ev.append(np.mean(pos % 2 == 0))
        lo = pos[pos <= 10]
        ev10.append(np.mean(lo % 2 == 0) if len(lo) else np.nan)
        n1, n2 = np.sum(pos == 1), np.sum(pos == 2)
        r12.append(n1 / n2 if n2 else np.nan)
    rows.append(dict(table=os.path.relpath(f, "/data2/rs_256/workdir/DPA"), n_sites=len(d), n_libs=len(libs),
                     libs_with_unit=int(np.sum(np.array(fits) >= 0.995)),
                     width_median=float(np.median(w)), width_frac_401=float(np.mean(w == 401)),
                     even_mean=np.nanmean(ev) if ev else np.nan, even_min=np.nanmin(ev) if ev else np.nan,
                     even_max=np.nanmax(ev) if ev else np.nan,
                     even_le10_mean=np.nanmean(ev10) if ev10 else np.nan,
                     ratio_raw1_raw2_median=np.nanmedian(r12) if r12 else np.nan))
out = pd.DataFrame(rows)
out.to_csv(sys.argv[1], sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(out.to_string(index=False))
stamp("done")
