# research/investigations/ub_composition/specific/code/cache_bins.py
"""Cache per-library 50 bp midpoint-bin fragment counts for the 12 adult H2AK119ub libraries.

Same fragment rules as ../../code/composition.py: MAPQ>=30, drop duplicates on (ch, left, span),
midpoint = left + span//2, bin = midpoint // 50, clipped to the last bin of the chromosome.
Verifies that class totals reproduce results/counts_H2AK119ubLate.tsv exactly; exits non-zero otherwise.
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
FRAG_DIR = Path("/data2/codex/work/retained/fragments")
OUT = Path("/data2/codex/work/scratch/opus/specific/bins")
REF = Path("/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv")
LIBS = {
    "Mut6": "SRR37101563", "Mut5": "SRR37101564", "Mut4": "SRR37101565", "Mut3": "SRR37101566",
    "Mut2": "SRR37101567", "Mut1": "SRR37101568", "Ctrl6": "SRR37101569", "Ctrl5": "SRR37101570",
    "Ctrl4": "SRR37101572", "Ctrl3": "SRR37101573", "Ctrl2": "SRR37101574", "Ctrl1": "SRR37101575",
}


def nbins():
    z = np.load(LABELS)
    return {c: z[f"lab_{c}"].size for c in CHROMS}


def cache(srr):
    sizes = nbins()
    t = pq.read_table(FRAG_DIR / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    out = {}
    for ch, sub in t.groupby("ch"):
        chrom = f"chr{int(ch)}"
        if chrom not in sizes:
            raise ValueError(f"{srr}: unexpected chromosome code {ch}")
        b = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
        b = np.minimum(b, sizes[chrom] - 1)
        out[chrom] = np.bincount(b, minlength=sizes[chrom]).astype(np.int32)
    for c in CHROMS:
        out.setdefault(c, np.zeros(sizes[c], dtype=np.int32))
    np.savez(OUT / f"{srr}.npz", **out)
    return srr, len(t)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as ex:  # process pools need /dev/shm, read-only here
        res = dict(ex.map(cache, LIBS.values()))
    z = np.load(LABELS)
    ref = pd.read_csv(REF, sep="\t").set_index("srr")
    bad = 0
    for name, srr in LIBS.items():
        b = np.load(OUT / f"{srr}.npz")
        cls = np.zeros(len(CLASSES), dtype=np.int64)
        for c in CHROMS:
            cls += np.bincount(z[f"lab_{c}"], weights=b[c], minlength=len(CLASSES)).astype(np.int64)
        r = ref.loc[srr]
        ok = res[srr] == r.n_unique and all(cls[i] == r[f"n_{k}"] for i, k in enumerate(CLASSES))
        bad += not ok
        print(name, srr, "unique", res[srr], "ref", r.n_unique, "classes_match", ok, flush=True)
    if bad:
        sys.exit(f"{bad} libraries failed reproduction")
    print("all 12 libraries reproduce n_unique and class totals")


if __name__ == "__main__":
    main()
