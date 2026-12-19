# research/reviews/opus_audit/align_filters/code/parity_scan.py
"""BAM-free test of each lab DiffBind run's counting mode.

With per-read counting (dba.count summits=TRUE: DiffBind's internal counter), a fragment whose two
mates both overlap a site adds 2, so raw counts are mostly even. With pair counting
(summarizeOverlaps, summits=FALSE or recentred summits=200) raw counts have no parity preference.
The normalized counts csv stores raw / size factor. For each library the smallest positive value is
taken as the unit (raw count 1); raw = normalized / unit must then be near-integer, which validates
the unit, and the fraction of even raw counts among raw >= 2 classifies the run.
Validated on the MeCP2 adult run (pairs, exact) and the P12 H2AK119ub run (reads, exact).
Usage: python parity_scan.py OUT_TSV
"""
import glob
import sys

import numpy as np
import pandas as pd

ROOTS = ["/data2/rs_256/workdir/DPA", "/data/rs_256/workdir/DPA"]


def scan(path):
    nc = pd.read_csv(path, nrows=None)
    cols = [c for c in nc.columns if c not in ("", "Unnamed: 0", "seqnames", "start", "end", "width", "strand")]
    out = []
    for c in cols:
        v = pd.to_numeric(nc[c], errors="coerce").to_numpy(float)
        v = v[np.isfinite(v) & (v > 0)]
        if v.size < 100:
            continue
        # the smallest positive value is k raw counts for some small k (raw = 1 may not occur);
        # take the smallest k for which every value is a near-integer multiple of min/k
        near_int, k_used = 0.0, None
        for k in range(1, 13):
            raw = v / (v.min() / k)
            near_int = np.mean(np.abs(raw - np.round(raw)) < 1e-3 * np.maximum(1, raw / 100))
            if near_int > 0.999:
                k_used = k
                break
        r = np.round(raw)
        big = r >= 2
        out.append({"column": c, "n_sites": int(v.size), "frac_near_integer": near_int, "unit_k": k_used,
                    "frac_even_raw_ge2": float(np.mean(r[big] % 2 == 0)) if big.any() else np.nan,
                    "median_raw": float(np.median(r))})
    return out


def main(outf):
    rows = []
    seen = set()
    for root in ROOTS:
        for p in sorted(glob.glob(f"{root}/**/*_normalized_counts.csv", recursive=True)):
            key = p.split("/DPA/")[1]
            if key in seen:
                continue
            seen.add(key)
            try:
                res = scan(p)
            except Exception as e:  # report, do not hide
                rows.append({"run": key, "column": "ERROR", "error": str(e)[:200]})
                continue
            for r in res:
                r["run"] = key
                rows.append(r)
    d = pd.DataFrame(rows)
    d.to_csv(outf, sep="\t", index=False)
    g = d[d.column != "ERROR"].groupby("run").agg(n_libs=("column", "size"), min_near_int=("frac_near_integer", "min"),
                                                  mean_even=("frac_even_raw_ge2", "mean"), min_even=("frac_even_raw_ge2", "min"),
                                                  max_even=("frac_even_raw_ge2", "max"))
    g["predicted_mode"] = np.where(g.min_near_int < 0.95, "unit not recovered",
                                   np.where(g.mean_even > 0.75, "reads (summits=TRUE)", np.where(g.mean_even < 0.6, "pairs", "unclear")))
    g.round(3).to_csv(outf.replace(".tsv", "_by_run.tsv"), sep="\t")
    pd.set_option("display.width", 250)
    print(g.round(3).to_string())


if __name__ == "__main__":
    main(sys.argv[1])
