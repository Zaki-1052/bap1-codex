# research/investigations/ub_composition/lab_trace/code/frag_coverage.py
"""Per-library 50 bp fragment coverage from the reprocessed adult H2AK119ub fragment files.

Each fragment [left, left+span) adds 1 to every 50 bp bin it overlaps (the analogue of
bamCoverage --binSize 50 with fragment extension). Two versions are written per library:
  all  : every fragment in the parquet (no MAPQ filter, no deduplication), closest to the
         lab's bamCoverage input, which had neither filter.
  q30u : MAPQ>=30 and unique (ch, left, span), the filter used by composition.py.
Counts are raw (not depth-scaled). Output: one .npz per library and version under --out,
keys chr1..chr19 (uint32), plus n_fragments.
"""
import argparse
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
FRAG_DIR = Path("/data2/codex/work/retained/fragments")
FAI = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai")
CHROMS = [f"chr{i}" for i in range(1, 20)]


def coverage(sub, nb):
    """Bin coverage via a difference array: +1 at the first bin, -1 after the last bin."""
    left = sub.left.to_numpy(np.int64)
    span = sub.span.to_numpy(np.int64)
    b0 = left // BIN
    b1 = (left + span - 1) // BIN + 1
    b1 = np.minimum(b1, nb)
    diff = np.bincount(b0, minlength=nb + 1)[: nb + 1] - np.bincount(b1, minlength=nb + 1)[: nb + 1]
    return np.cumsum(diff[:nb]).astype(np.uint32)


def run(args):
    srr, out = args
    sizes = pd.read_csv(FAI, sep="\t", header=None, index_col=0)[1].to_dict()
    t = pq.read_table(FRAG_DIR / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    versions = {"all": t, "q30u": t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])}
    for name, df in versions.items():
        arrs = {}
        for ch, sub in df.groupby("ch"):
            chrom = f"chr{int(ch)}"
            nb = (sizes[chrom] + BIN - 1) // BIN
            arrs[chrom] = coverage(sub, nb)
        missing = [c for c in CHROMS if c not in arrs]
        if missing:
            raise RuntimeError(f"{srr} {name}: no fragments on {missing}")
        np.savez(Path(out) / f"{srr}_{name}.npz", n_fragments=np.int64(len(df)), **arrs)
    return srr, len(t), len(versions["q30u"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--srr", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--procs", type=int, default=6)
    a = ap.parse_args()
    Path(a.out).mkdir(parents=True, exist_ok=True)
    if a.procs == 1:  # the sandbox has no writable /dev/shm; parallelize with xargs -P instead
        for s in a.srr:
            print(*run((s, a.out)), flush=True)
        return
    with Pool(a.procs) as p:
        for r in p.imap_unordered(run, [(s, a.out) for s in a.srr]):
            print(*r, flush=True)


if __name__ == "__main__":
    main()
