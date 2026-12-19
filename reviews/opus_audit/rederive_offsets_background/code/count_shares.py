# research/reviews/opus_audit/rederive_offsets_background/code/count_shares.py
"""Blind re-derivation, parts (b) and (c): class and Hox fragment counts per library.

Counting rule (as specified in the audit brief): MAPQ >= 30; duplicates collapsed on
(ch, left, span); fragment midpoint = left + span // 2 (0-based); midpoint bin
= midpoint // 50; class from my build_bins.py labels. Fragments whose midpoint
bin is unreadable are dropped from the readable denominator.

Outputs one row per library with counts in the seven classes, unreadable, Hox
(span and gene-union definitions, per cluster), and raw/MAPQ/unique totals.
Also writes chr19 1 kb unique-fragment counts for the track identity check.
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CLASSES = ["unreadable", "me3_only", "bivalent", "active", "ub_other", "flank", "quiet_genic", "quiet_inter"]
RET = "/data2/codex/work/retained"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def library_table():
    m = pd.read_csv(META, sep="\t")
    rows = []
    for f in sorted(glob.glob(f"{RET}/fragments/SRR*.parquet")):
        acc = os.path.basename(f).split(".")[0]
        r = m[m.run_accession == acc]
        if len(r) != 1:
            raise ValueError(f"no metadata for {acc}")
        r = r.iloc[0]
        rows.append(dict(path=f, source="astra_public", accession=acc, name=r.public_name,
                         date=r.collection_date, sex=r.sex))
    for f in sorted(glob.glob(f"{RET}/opus/fragments_me3_adult/SRR*.parquet")):
        acc = os.path.basename(f).split(".")[0]
        r = m[m.run_accession == acc].iloc[0]
        rows.append(dict(path=f, source="opus_me3_realigned", accession=acc, name=r.public_name,
                         date=r.collection_date, sex=r.sex))
    for f in sorted(glob.glob(f"{RET}/opus/fragments/*.parquet")):
        nm = os.path.basename(f).replace(".parquet", "")
        if nm.startswith("RING1B"):
            _, prep, idx, cond = nm.split("_")
            rows.append(dict(path=f, source="opus_lab_bam", accession="", name=nm, date=prep, sex=""))
        else:
            r = m[m.public_name == nm]
            if len(r) != 1:
                raise ValueError(f"no metadata for {nm}")
            r = r.iloc[0]
            rows.append(dict(path=f, source="opus_lab_bam", accession=r.run_accession, name=nm,
                             date=r.collection_date, sex=r.sex))
    return pd.DataFrame(rows)


def one(args):
    row, binsfile = args
    z = np.load(binsfile)
    t = pq.read_table(row["path"], columns=["ch", "left", "span", "mapq"])
    ch = t.column("ch").to_numpy().astype(np.uint64)
    left = t.column("left").to_numpy().astype(np.uint64)
    span = t.column("span").to_numpy().astype(np.uint64)
    mapq = t.column("mapq").to_numpy()
    n_raw = ch.size
    keep = mapq >= 30
    n_q = int(keep.sum())
    key = (ch[keep] << np.uint64(44)) | (left[keep] << np.uint64(16)) | span[keep]
    if int(left.max()) >= 2 ** 28 or int(span.max()) >= 2 ** 16 or int(ch.max()) > 19 or int(ch.min()) < 1:
        raise ValueError("key packing assumption violated")
    key = np.unique(key)
    n_u = key.size
    uch = (key >> np.uint64(44)).astype(np.int64)
    uleft = ((key >> np.uint64(16)) & np.uint64(2 ** 28 - 1)).astype(np.int64)
    uspan = (key & np.uint64(2 ** 16 - 1)).astype(np.int64)
    mid = uleft + uspan // 2
    out = dict(name=row["name"], n_raw=n_raw, n_mapq30=n_q, n_unique=n_u)
    cls_counts = np.zeros(8, dtype=np.int64)
    hs = np.zeros(5, dtype=np.int64)
    hg = np.zeros(5, dtype=np.int64)
    chr19 = None
    for i in range(1, 20):
        c = f"chr{i}"
        sel = uch == i
        b = mid[sel] // BIN
        cls = z[f"cls_{c}"]
        if b.size and b.max() >= cls.size:
            raise ValueError(f"{row['name']} {c}: midpoint bin beyond chromosome")
        cls_counts += np.bincount(cls[b], minlength=8)
        hs += np.bincount(z[f"hoxspan_{c}"][b], minlength=5)
        hg += np.bincount(z[f"hoxgene_{c}"][b], minlength=5)
        if i == 19:
            chr19 = np.bincount(b // 20, minlength=(cls.size + 19) // 20)
    for k, n in enumerate(CLASSES):
        out[n] = int(cls_counts[k])
    for k, cl in enumerate("abcd", start=1):
        out[f"hoxspan_{cl}"] = int(hs[k])
        out[f"hoxgene_{cl}"] = int(hg[k])
    out["hoxspan"] = int(hs[1:].sum())
    out["hoxgene"] = int(hg[1:].sum())
    out["readable_total"] = int(cls_counts[1:].sum())
    return out, chr19


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bins", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chr19", required=True)
    ap.add_argument("--shard", default="0/1", help="i/n: process every n-th job starting at i (run shards as separate processes; multiprocessing semaphores are unavailable in this sandbox)")
    a = ap.parse_args()
    log(f"args {vars(a)}")
    libs = library_table()
    log(f"{len(libs)} libraries")
    si, sn = (int(x) for x in a.shard.split("/"))
    jobs = [(r.to_dict(), a.bins) for _, r in libs.iterrows()][si::sn]
    res = []
    for j in jobs:
        log(f"start {j[0]['name']}")
        res.append(one(j))
    df = pd.DataFrame([r[0] for r in res]).merge(libs, on="name")
    df.to_csv(a.out, sep="\t", index=False)
    np.savez_compressed(a.chr19, **{r[0]["name"]: r[1] for r in res})
    log("\n" + df.drop(columns=["path"]).to_string())
    log("done")


if __name__ == "__main__":
    sys.exit(main())
