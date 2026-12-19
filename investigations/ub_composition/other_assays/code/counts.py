# research/investigations/ub_composition/other_assays/code/counts.py
"""Class-share counts for RING1B, P12 H2AK119ub and adult H3K27me3 CUT&RUN libraries.

Uses the same 50 bp control-defined adult label array and the same counting rule as
../../code/composition.py (library_counts): MAPQ >= 30, duplicates collapsed on (chrom, left, span),
autosomal midpoint bin = (left + span // 2) // 50, class from lab_chrN, overlay from ovl_chrN.

Two fragment definitions are supported.
  route 'pairs'    : fragment parquet in the layout of Astra's pairs.cpp (outer endpoints of both
                     mates, MAPQ = minimum of the two mates). Identical to the reference H2AK119ub run.
  route 'samtools' : samtools view -f 0x42 -F 0x904 -q 30 (proper-pair read 1, read-1 MAPQ only);
                     fragment = [pos-1, pos-1+|TLEN|) if TLEN > 0 else [mpos-1, mpos-1+|TLEN|).
                     Every read-1 record is used (both TLEN signs), so no pair is dropped by orientation.
Each route also reports the counts without duplicate collapsing.
"""
import argparse
import io
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
SAMTOOLS = "/data2/codex/work/environments/mariner_env/bin/samtools"


def load_labels(path=LABELS):
    z = np.load(path)
    return {c: z[f"lab_{c}"] for c in CHROMS}, {c: z[f"ovl_{c}"] for c in CHROMS}


def tally(ch, left, span, labels, ovl, prefix):
    """Class and overlay counts for fragments given as arrays (ch is 1..19)."""
    cls = np.zeros(len(CLASSES), dtype=np.int64)
    ov = np.zeros(4, dtype=np.int64)
    for k in range(1, 20):
        sel = ch == k
        if not sel.any():
            continue
        chrom = f"chr{k}"
        mid = (left[sel].astype(np.int64) + span[sel].astype(np.int64) // 2) // BIN
        lab = labels[chrom]
        mid = np.minimum(mid, lab.size - 1)
        cls += np.bincount(lab[mid], minlength=len(CLASSES))
        ov += np.bincount(ovl[chrom][mid], minlength=4)
    rec = {f"{prefix}n_{c}": int(cls[i]) for i, c in enumerate(CLASSES)}
    rec.update({f"{prefix}n_ov_up": int(ov[1]), f"{prefix}n_ov_down": int(ov[2]), f"{prefix}n_ov_invariant": int(ov[3])})
    return rec


def counts_from_frame(t, labels, ovl, n_all):
    """t has columns ch (1..19), left, span, mapq. Mirrors composition.library_counts plus a no-dedup tally."""
    t = t[t.mapq >= 30]
    n_q30 = len(t)
    rec = {"n_all": int(n_all), "n_q30": int(n_q30)}
    rec.update(tally(t.ch.to_numpy(), t.left.to_numpy(), t.span.to_numpy(), labels, ovl, prefix="dup_"))
    t = t.drop_duplicates(["ch", "left", "span"])
    rec["n_unique"] = int(len(t))
    rec.update(tally(t.ch.to_numpy(), t.left.to_numpy(), t.span.to_numpy(), labels, ovl, prefix=""))
    return rec


def from_parquet(path, labels, ovl):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    return counts_from_frame(t, labels, ovl, n_all=len(t))


def from_bam_samtools(path, labels, ovl, threads=2):
    """Read-1 route. Also returns the read-name accession prefixes seen (for identity checks)."""
    cmd = [SAMTOOLS, "view", "-@", str(threads), "-f", "0x42", "-F", "0x904", "-q", "30", str(path)]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE)
    cut = subprocess.Popen(["cut", "-f", "1,3,4,7,8,9"], stdin=p.stdout, stdout=subprocess.PIPE)
    p.stdout.close()
    frames, prefixes, n_rec, n_nonauto, n_rnext = [], {}, 0, 0, 0
    reader = pd.read_csv(cut.stdout, sep="\t", header=None, names=["qname", "rname", "pos", "rnext", "pnext", "tlen"],
                         dtype={"qname": str, "rname": str, "pos": np.int64, "rnext": str, "pnext": np.int64,
                                "tlen": np.int64}, chunksize=5_000_000, engine="c")
    for ch in reader:
        n_rec += len(ch)
        # Accession prefix for SRA-style names (SRRxxxx.n); otherwise the instrument field before the first ':'.
        # (A first version used the text before '.', which for Illumina names kept whole read names.)
        q = ch.qname
        pre = q.where(~q.str.startswith("SRR"), q.str.split(".", n=1).str[0])
        pre = pre.where(pre.str.startswith("SRR"), pre.str.split(":", n=1).str[0]).value_counts()
        for k, v in pre.items():
            prefixes[k] = prefixes.get(k, 0) + int(v)
        n_rnext += int((ch.rnext != "=").sum())
        ch = ch[ch.rname.isin(CHROMS)]
        ch = ch[ch.rnext == "="]
        tl = ch.tlen.to_numpy()
        pos = np.where(tl > 0, ch.pos.to_numpy(), ch.pnext.to_numpy()) - 1
        frames.append(pd.DataFrame({"ch": ch.rname.str[3:].astype(np.uint8).to_numpy(), "left": pos.astype(np.int64),
                                    "span": np.abs(tl).astype(np.int64), "mapq": np.full(len(ch), 30, np.uint8)}))
    rc1, rc2 = cut.wait(), p.wait()
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError(f"samtools failed on {path}: {rc2} {rc1}")
    t = pd.concat(frames, ignore_index=True)
    n_zero = int((t.span == 0).sum())
    t = t[t.span > 0]
    rec = counts_from_frame(t, labels, ovl, n_all=n_rec)
    rec.update({"n_read1_q30_records": n_rec, "n_autosomal": int(len(t)), "n_tlen0_dropped": n_zero,
                "n_rnext_not_equal": n_rnext, "qname_prefixes": json.dumps(prefixes)})
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True, help="TSV with columns sample, assay, path, route, and metadata")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    labels, ovl = load_labels()
    man = pd.read_csv(a.manifest, sep="\t", dtype=str)
    recs = []
    for r in man.itertuples():
        if r.route == "pairs":
            rec = from_parquet(r.path, labels, ovl)
        elif r.route == "samtools":
            rec = from_bam_samtools(r.path, labels, ovl, a.threads)
        else:
            raise ValueError(r.route)
        rec = {**r._asdict(), **rec}
        rec.pop("Index", None)
        recs.append(rec)
        print(json.dumps({k: v for k, v in rec.items() if k != "qname_prefixes"}), file=sys.stderr, flush=True)
        pd.DataFrame(recs).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
