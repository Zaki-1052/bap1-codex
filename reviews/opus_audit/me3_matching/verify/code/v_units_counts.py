# research/reviews/opus_audit/me3_matching/verify/code/v_units_counts.py
"""Independent recount for the me3_matching verification (does not reuse the auditor's segments or counts).

Units (different from the auditor's segments, which also split on the control-H3K27ac-peak bit):
  * active units: maximal runs of 50 bp bins with class 'active' (lab code 4) and one constant
    DiffBind overlay code (0 none, 1 up, 2 down, 3 invariant), from labels_50bp.npz;
  * every other readable bin is pooled into one cell per (class, overlay) (28 - 4 active cells);
  * unreadable bins (lab code 7) are dropped (O1's readable denominator excludes them).
Fragments: MAPQ >= 30, exact duplicates on (ch, left, span) dropped with pandas, autosomes 1-19,
midpoint bin (left + span // 2) // 50 clipped to the last bin (O1 rule).

Usage: v_units_counts.py units            -> scratch/units.parquet, scratch/bin2unit.npz
       v_units_counts.py count LIB PATH   -> scratch/counts/LIB.npy (+ .tsv summary)
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
SCR = Path("/data2/codex/work/scratch/opus_audit/me3_matching_verify")
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]


def build_units():
    z = np.load(LABELS)
    rows, b2u = [], {}
    nxt = 0
    for i in range(1, 20):
        lab = z[f"lab_chr{i}"].astype(np.int64)
        ovl = z[f"ovl_chr{i}"].astype(np.int64)
        nb = lab.size
        u = np.full(nb, -1, dtype=np.int64)
        act = lab == 4
        # run boundaries where (active, ovl) changes
        key = np.where(act, ovl, -1)
        brk = np.flatnonzero(np.diff(key) != 0) + 1
        st = np.r_[0, brk]
        en = np.r_[brk, nb]
        keep = key[st] >= 0
        st, en = st[keep], en[keep]
        ids = np.arange(st.size) + nxt
        for s, e, k in zip(st, en, ids):
            u[s:e] = k
        rows.append(pd.DataFrame({"unit": ids, "chrom": i, "b0": st, "b1": en, "n_bins": en - st, "lab": 4,
                                  "ovl": ovl[st], "kind": "active_run"}))
        nxt += st.size
        b2u[i] = u
    # pooled cells for non-active readable bins
    cell_id = {}
    for li, c in enumerate(CLASSES):
        if c == "active":
            continue
        for o in range(4):
            cell_id[(li, o)] = nxt
            nxt += 1
    terr = {k: 0 for k in cell_id}
    for i in range(1, 20):
        lab = z[f"lab_chr{i}"].astype(np.int64)
        ovl = z[f"ovl_chr{i}"].astype(np.int64)
        u = b2u[i]
        for (li, o), cid in cell_id.items():
            m = (lab == li) & (ovl == o)
            u[m] = cid
            terr[(li, o)] += int(m.sum())
        b2u[i] = u.astype(np.int32)
    rows.append(pd.DataFrame([{"unit": cid, "chrom": 0, "b0": -1, "b1": -1, "n_bins": terr[k], "lab": k[0], "ovl": k[1],
                               "kind": "cell"} for k, cid in cell_id.items()]))
    U = pd.concat(rows, ignore_index=True)
    if not np.array_equal(U.unit.to_numpy(), np.arange(len(U))):
        raise RuntimeError("unit ids not contiguous")
    SCR.mkdir(parents=True, exist_ok=True)
    U.to_parquet(SCR / "units.parquet", index=False)
    np.savez_compressed(SCR / "bin2unit.npz", **{f"chr{i}": b2u[i] for i in range(1, 20)})
    a = U[U.kind == "active_run"]
    print("active runs by overlay:", a.groupby("ovl").n_bins.agg(["size", "sum"]).to_dict(), flush=True)
    print("total units", len(U), flush=True)


def count(lib, path):
    z = np.load(SCR / "bin2unit.npz")
    b2u = {i: z[f"chr{i}"] for i in range(1, 20)}
    nunit = int(max(v.max() for v in b2u.values())) + 1
    df = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    n_all = len(df)
    df = df[df.mapq >= 30]
    n_q = len(df)
    df = df.drop_duplicates(["ch", "left", "span"])
    n_u = len(df)
    cnt = np.zeros(nunit, dtype=np.int64)
    readable = 0
    for i in range(1, 20):
        sub = df[df.ch == i]
        mid = (sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN
        mid = np.minimum(mid, b2u[i].size - 1)
        u = b2u[i][mid]
        u = u[u >= 0]
        readable += u.size
        cnt += np.bincount(u, minlength=nunit)
    (SCR / "counts").mkdir(exist_ok=True)
    np.save(SCR / "counts" / f"{lib}.npy", cnt)
    pd.DataFrame([dict(library=lib, path=path, n_all=n_all, n_q30=n_q, n_unique=n_u, readable=readable)]).to_csv(
        SCR / "counts" / f"{lib}.tsv", sep="\t", index=False)
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), lib, n_all, n_q, n_u, readable, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "units":
        build_units()
    elif sys.argv[1] == "count":
        count(sys.argv[2], sys.argv[3])
    else:
        raise SystemExit("usage")
