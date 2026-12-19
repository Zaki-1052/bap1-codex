# research/reviews/opus_audit/code_delegates_1/verify/code/v1_midpoint_bins.py
"""Verifier step V1 (independent of the delegate and auditor code).

For each of the 12 adult H2AK119ub libraries (public fragment parquets), keep MAPQ>=30 and
unique (ch, left, span) fragments, then write:
  * per-50-bp-bin midpoint counts (int32 per autosome) to scratch, and
  * per-library fragment statistics: n_unique, n_readable_mid (midpoint in a bin whose
    label != unreadable), mean bins overlapped per fragment (all bins and readable bins only),
    mean fragment span.
The readable mask is the label array of the primary (label 7 = unreadable); its building is
not re-derived here.
Library identity comes from public_metadata.tsv (public_name, collection_date, genotype),
not from the delegates' hard-coded maps.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
FRAG = Path("/data2/codex/work/retained/fragments")
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
OUT = Path("/data2/codex/work/scratch/opus_audit/code_delegates_1_verify/mid")


def libs():
    m = pd.read_csv(META, sep="\t", dtype=str)
    m = m[m.public_name.str.startswith("H2AK119ubLate", na=False)]
    return m


def run(srr):
    z = np.load(LABELS)
    t = pq.read_table(FRAG / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    n_all = len(t)
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    arrs = {}
    n_read_mid = 0
    cov_all = 0
    cov_read = 0
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        lab = z[f"lab_{c}"]
        nb = lab.size
        left = sub.left.to_numpy(np.int64)
        span = sub.span.to_numpy(np.int64)
        mid = np.minimum((left + span // 2) // BIN, nb - 1)
        cnt = np.bincount(mid, minlength=nb).astype(np.int32)
        arrs[c] = cnt
        readable = lab != 7
        n_read_mid += int(cnt[readable].sum())
        b0 = left // BIN
        b1 = np.minimum((left + span - 1) // BIN + 1, nb)
        cov_all += int((b1 - b0).sum())
        cs = np.concatenate([[0], np.cumsum(readable.astype(np.int64))])
        cov_read += int((cs[b1] - cs[b0]).sum())
    np.savez(OUT / f"{srr}.npz", **arrs)
    return {"srr": srr, "n_all": n_all, "n_unique": len(t), "n_readable_mid": n_read_mid,
            "cov_all_per_frag": cov_all / len(t), "cov_readable_per_frag": cov_read / len(t),
            "cov_readable_total": cov_read, "mean_span": float(t.span.mean())}


def main():
    # No writable /dev/shm in this sandbox, so multiprocessing.Pool fails (first attempt, see log).
    # Usage: v1_midpoint_bins.py one SRR   -> writes OUT/SRR.stats.tsv (run via xargs -P 4)
    #        v1_midpoint_bins.py merge OUT.tsv
    OUT.mkdir(parents=True, exist_ok=True)
    m = libs()
    if sys.argv[1] == "one":
        pd.DataFrame([run(sys.argv[2])]).to_csv(OUT / f"{sys.argv[2]}.stats.tsv", sep="\t", index=False)
        return
    res = [pd.read_csv(OUT / f"{s}.stats.tsv", sep="\t").iloc[0].to_dict() for s in m.run_accession]
    r = pd.DataFrame(res).merge(m[["run_accession", "public_name", "collection_date"]], left_on="srr", right_on="run_accession")
    r = r.drop(columns="run_accession")
    out = Path(sys.argv[2])
    r.to_csv(out, sep="\t", index=False)
    print(r.to_string(index=False))
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "done", flush=True)


if __name__ == "__main__":
    main()
