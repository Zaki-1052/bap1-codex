# research/reviews/opus_audit/me3_matching/code/count_libs.py
"""Count each library's fragments per segment (build_segments.py) with the O1 rules.

Rules copied from class_overlay.py / composition.py: MAPQ >= 30, drop exact duplicates on
(ch, left, span), autosomes 1-19, midpoint bin = (left + span // 2) // 50 clipped to the
chromosome's last bin, readable denominator = fragments whose midpoint bin is readable
(class codes 0-6). Writes one .npy count vector per library plus a summary table.

Usage: count_libs.py MANIFEST.tsv OUTDIR NWORKERS
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
SCR = Path("/data2/codex/work/scratch/opus_audit/me3_matching")
_binseg = None
_nseg = None


def _init():
    global _binseg, _nseg
    z = np.load(SCR / "binseg.npz")
    _binseg = {i: z[f"chr{i}"] for i in range(1, 20)}
    _nseg = int(max(v.max() for v in _binseg.values())) + 1


def count_one(row):
    name, path, outdir = row["library"], row["path"], row["outdir"]
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"])
    ch = t.column("ch").to_numpy().astype(np.uint64)
    left = t.column("left").to_numpy().astype(np.uint64)
    span = t.column("span").to_numpy().astype(np.uint64)
    mapq = t.column("mapq").to_numpy()
    n_all = ch.size
    q = mapq >= 30
    ch, left, span = ch[q], left[q], span[q]
    n_q30 = ch.size
    key = (ch << np.uint64(48)) | (left << np.uint64(16)) | span
    key = np.unique(key)  # exact duplicates on (ch, left, span)
    n_unique = key.size
    ch = (key >> np.uint64(48)).astype(np.int64)
    left = ((key >> np.uint64(16)) & np.uint64(0xFFFFFFFF)).astype(np.int64)
    span = (key & np.uint64(0xFFFF)).astype(np.int64)
    cnt = np.zeros(_nseg, dtype=np.int64)
    n_auto = 0
    readable = 0
    for i in range(1, 20):
        sel = ch == i
        if not sel.any():
            continue
        bs = _binseg[i]
        mid = np.minimum((left[sel] + span[sel] // 2) // BIN, bs.size - 1)
        s = bs[mid]
        n_auto += mid.size
        ok = s >= 0
        readable += int(ok.sum())
        cnt += np.bincount(s[ok], minlength=_nseg)
    np.save(Path(outdir) / f"{name}.npy", cnt.astype(np.int32))
    return dict(library=name, n_all=n_all, n_q30=n_q30, n_unique=n_unique, n_auto=n_auto, readable_total=readable)


def main():
    man = pd.read_csv(sys.argv[1], sep="\t", dtype=str)
    outdir = Path(sys.argv[2])
    outdir.mkdir(parents=True, exist_ok=True)
    rows = [dict(library=r.library, path=r.path, outdir=str(outdir)) for r in man.itertuples()
            if not (outdir / f"{r.library}.npy").exists()]
    # The sandbox has no writable /dev/shm, so multiprocessing locks fail; NWORKERS must be 1 and
    # parallelism is obtained by running several invocations on disjoint manifests.
    if int(sys.argv[3]) != 1:
        raise SystemExit("run with NWORKERS=1 (no multiprocessing in this sandbox)")
    _init()
    for row in rows:
        rec = count_one(row)
        print(rec, flush=True)
        pd.DataFrame([rec]).to_csv(outdir / f"{rec['library']}.summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
