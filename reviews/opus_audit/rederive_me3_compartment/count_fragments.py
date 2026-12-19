# research/reviews/opus_audit/rederive_me3_compartment/count_fragments.py
"""Count unique MAPQ>=30 fragments per library into a sparse table keyed by
(25 kb PC1 bin, class, DiffBind overlay, distance bin to nearest control H3K27ac peak,
in-K27ac-peak flag, whole-K27ac-peak label). Also writes the territory (readable 50 bp bins)
on the same keys. Blind implementation; no Opus code consulted.

Order: MAPQ >= 30 filter, then duplicate collapse on (ch, left, span), midpoint bin
(left + span // 2) // 50. Unreadable midpoints are kept in the table with class 0 and dropped
later from denominators.
"""
import sys, time, os
import numpy as np, pandas as pd, pyarrow.parquet as pq
from multiprocessing import get_context

LAB = "/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/labels.npz"
OUTD = "/data2/codex/work/scratch/opus_audit/rederive_me3_compartment/counts"
HERE = os.path.dirname(os.path.abspath(__file__))
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
CH = [f"chr{i}" for i in range(1, 20)]
EDGES = np.array([0, 5000, 10000, 20000, 50000, 100000, 200000, 500000], np.int64)
# dbin: 0 inside (d==0), 1 (0,5k], 2 (5,10k], 3 (10,20k], 4 (20,50k], 5 (50,100k], 6 (100,200k], 7 (200,500k], 8 >500k
NCLS, NOVL, NDB, NAC, NPK = 8, 4, 9, 2, 4
CELLS = NCLS * NOVL * NDB * NAC * NPK


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def load_cells():
    z = np.load(LAB)
    cell, pc = {}, {}
    for i, c in enumerate(CH, start=1):
        d = z[f"acd_{c}"].astype(np.int64)
        db = np.searchsorted(EDGES, d, side="left").astype(np.int64)  # d==0 ->0, (0,5k]->1, ... >500k ->8
        code = ((((z[f"cls_std_{c}"].astype(np.int64) * NOVL + z[f"ovl_{c}"]) * NDB + db) * NAC
                 + z[f"ac_{c}"]) * NPK + z[f"acpk_{c}"])
        cell[i] = code.astype(np.int32)
        pc[i] = z[f"pc1i_{c}"].astype(np.int64) + 1  # 0 = not in PC1 table
    return cell, pc


CELL, PC = None, None


def count_lib(args):
    lib, path = args
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"])
    ch = t.column("ch").to_numpy(); left = t.column("left").to_numpy().astype(np.int64)
    span = t.column("span").to_numpy().astype(np.int64); mq = t.column("mapq").to_numpy()
    n_all = len(ch)
    if not set(np.unique(ch)).issubset(set(range(1, 20))):
        raise ValueError(f"{lib}: non-autosomal chromosome codes")
    keep = mq >= 30
    ch, left, span = ch[keep], left[keep], span[keep]
    n_q = len(ch)
    k = (ch.astype(np.int64) << 48) | (left << 16) | span
    if (span >= 2**16).any() or (left >= 2**32).any():
        raise ValueError("key overflow")
    k = np.unique(k)
    ch = (k >> 48).astype(np.int64); left = (k >> 16) & 0xFFFFFFFF; span = k & 0xFFFF
    n_u = len(k)
    mid = (left + span // 2) // 50
    keys = np.empty(n_u, np.int64)
    for c in range(1, 20):
        s = ch == c
        b = mid[s]
        if (b >= len(CELL[c])).any():
            raise ValueError(f"{lib}: midpoint beyond chr{c} end")
        keys[s] = PC[c][b] * CELLS + CELL[c][b]
    u, n = np.unique(keys, return_counts=True)
    df = pd.DataFrame({"key": u, "n": n})
    df.to_parquet(f"{OUTD}/{lib}.parquet", index=False)
    return lib, n_all, n_q, n_u


def territory():
    rows = []
    z = np.load(LAB)
    for i, c in enumerate(CH, start=1):
        keys = PC[i] * CELLS + CELL[i]
        u, n = np.unique(keys, return_counts=True)
        rows.append(pd.DataFrame({"key": u, "n": n}))
    df = pd.concat(rows).groupby("key", as_index=False).n.sum()
    df.to_parquet(f"{OUTD}/_territory.parquet", index=False)


def main():
    global CELL, PC
    os.makedirs(OUTD, exist_ok=True)
    libs = pd.read_csv(f"{HERE}/libraries.tsv", sep="\t")
    meta = pd.read_csv(META, sep="\t")
    # identity check of SRR-named parquets against public metadata
    for _, r in libs.iterrows():
        base = os.path.basename(r.path).replace(".parquet", "")
        if base.startswith("SRR"):
            m = meta[meta.run_accession == base]
            if len(m) != 1 or m.public_name.iloc[0] != r.lib or m.collection_date.iloc[0] != r.date:
                raise ValueError(f"metadata mismatch for {r.lib} {base}")
        elif base.startswith("H3K27me3Early"):
            m = meta[meta.public_name == r.lib]
            if len(m) != 1 or m.collection_date.iloc[0] != r.date:
                raise ValueError(f"metadata mismatch for {r.lib}")
    log("metadata identities verified for SRR-named and P12 libraries")
    CELL, PC = load_cells()
    log("cells loaded")
    territory()
    log("territory written")
    todo = [(r.lib, r.path) for _, r in libs.iterrows()]
    # sequential: multiprocessing semaphores are unavailable in this sandbox (read-only /dev/shm)
    for item in todo:
        lib, a, q, u = count_lib(item)
        log(f"{lib} fragments {a} mapq30 {q} unique {u}")
    log("done")


if __name__ == "__main__":
    main()
