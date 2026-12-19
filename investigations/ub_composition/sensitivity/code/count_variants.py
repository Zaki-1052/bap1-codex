# research/investigations/ub_composition/sensitivity/code/count_variants.py
"""Count each library's fragment midpoints in control-defined 50 bp classes under several read filters.

One parquet load per library. Filters (fragments are proper autosomal pairs; mapq = min of both mates):
  q30_dedup          MAPQ>=30, collapse identical (ch, left, span)       <- primary definition
  q30_all            MAPQ>=30, no duplicate collapsing                   (a)
  q1_dedup           MAPQ>=1, collapse                                   (b)
  q42_dedup          MAPQ>=42 (bowtie2 maximum), collapse                (b)
  q30_dedup_lt150    as primary, span < 150 bp                            (c)
  q30_dedup_150to300 as primary, 150 <= span <= 300                       (c)
  q30_dedup_gt300    as primary, span > 300 (reported so length bands sum to the primary)
Duplicates are collapsed AFTER the MAPQ filter, matching ../../code/composition.py.

Label schemes (per-bin integer codes; counts are bincounts of the midpoint bin code):
  main  = lab + 8*(ovl + 4*(dac + 12*(tierN + 6*tierT)))   lab: primary 5 kb labels; ovl: DiffBind ub overlay;
                                                         dac/tierN/tierT from labels_extra.py      (13,824 codes)
  flank = lab2k + 8*lab20k                                labels rebuilt with 2 kb and 20 kb flanks  (64 codes)
  fullx = labfull + 8*lab                                 labels with full-mm10 readability x primary labels (64)
Outputs per library: <mapping>_<srr>.tsv.gz (variant, scheme, code, count; nonzero only) and a JSON receipt.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import pandas as pd

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
R = Path("/data2/codex/work/retained/opus/ub_composition")
LABELS = {"base": R / "labels_50bp.npz", "extra": R / "labels_50bp_extra.npz", "f2k": R / "labels_50bp_flank2000.npz",
          "f20k": R / "labels_50bp_flank20000.npz", "full": R / "labels_50bp_fullmm10_flank5000.npz"}
FRAG = {"lab": Path("/data2/codex/work/retained/fragments"), "full": Path("/data2/codex/work/retained/masking/fragments")}
LAB_FAI = Path("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai")
NDIST = 12  # distance classes in labels_extra.py
NCODE = {"main": 8 * 4 * NDIST * 6 * 6, "flank": 64, "fullx": 64}
VARIANTS = ["q30_dedup", "q30_all", "q1_dedup", "q42_dedup", "q30_dedup_lt150", "q30_dedup_150to300", "q30_dedup_gt300"]

SCHEME = {}  # filled in the parent before fork; shared copy-on-write


def load_schemes():
    z = {k: np.load(v) for k, v in LABELS.items()}
    for c in CHROMS:
        lab = z["base"][f"lab_{c}"].astype(np.uint16)
        ovl = z["base"][f"ovl_{c}"].astype(np.uint16)
        dac = z["extra"][f"dac_{c}"].astype(np.uint16)
        tn = z["extra"][f"tierN_{c}"].astype(np.uint16)
        tt = z["extra"][f"tierT_{c}"].astype(np.uint16)
        sizes = {lab.size, ovl.size, dac.size, tn.size, tt.size, z["f2k"][f"lab_{c}"].size,
                 z["f20k"][f"lab_{c}"].size, z["full"][f"lab_{c}"].size}
        if len(sizes) != 1:
            raise RuntimeError(f"{c}: label arrays differ in length {sizes}")
        if int(dac.max()) >= NDIST:
            raise RuntimeError(f"{c}: distance class {int(dac.max())} exceeds NDIST")
        SCHEME[("main", c)] = lab + 8 * (ovl + 4 * (dac + NDIST * (tn + 6 * tt)))
        SCHEME[("flank", c)] = z["f2k"][f"lab_{c}"].astype(np.uint16) + 8 * z["f20k"][f"lab_{c}"].astype(np.uint16)
        SCHEME[("fullx", c)] = z["full"][f"lab_{c}"].astype(np.uint16) + 8 * lab


def territory():
    rows = []
    for s, n in NCODE.items():
        tot = np.zeros(n, dtype=np.int64)
        for c in CHROMS:
            tot += np.bincount(SCHEME[(s, c)], minlength=n)
        rows += [(s, i, int(v)) for i, v in enumerate(tot) if v]
    return pd.DataFrame(rows, columns=["scheme", "code", "bins"])


def first_of_runs(ch, left, span):
    """True at the first fragment of each run of identical (ch, left, span); input must be sorted on that key."""
    f = np.ones(ch.size, dtype=bool)
    f[1:] = (ch[1:] != ch[:-1]) | (left[1:] != left[:-1]) | (span[1:] != span[:-1])
    return f


def count_library(job):
    mapping, srr, outdir = job
    sizes = pd.read_csv(LAB_FAI, sep="\t", header=None, index_col=0)[1].to_dict()
    t = pq.read_table(FRAG[mapping] / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"])
    ch = t.column("ch").to_numpy().astype(np.int64)
    left = t.column("left").to_numpy().astype(np.int64)
    span = t.column("span").to_numpy().astype(np.int64)
    mapq = t.column("mapq").to_numpy()
    del t
    # files were written sorted on (ch, left, span, mapq, fwd_r1); verify (ch, left, span) order
    d_ch = np.diff(ch)
    d_left = np.diff(left)
    d_span = np.diff(span)
    bad = (d_ch < 0) | ((d_ch == 0) & (d_left < 0)) | ((d_ch == 0) & (d_left == 0) & (d_span < 0))
    if bad.any():
        raise RuntimeError(f"{srr}: fragments not sorted on (ch, left, span)")
    del d_ch, d_left, d_span, bad
    rec = {"mapping": mapping, "srr": srr, "n_all": int(ch.size)}
    # chromosome coding check: each ch's maximum end must fit inside the named chromosome
    ends = left + span
    for k in range(1, 20):
        m = ch == k
        if not m.any():
            raise RuntimeError(f"{srr}: no fragments on ch {k}")
        mx = int(ends[m].max())
        L = sizes[f"chr{k}"]
        if mx > L:
            raise RuntimeError(f"{srr}: ch {k} end {mx} exceeds chr{k} length {L}")
        rec[f"maxend_frac_ch{k}"] = round(mx / L, 6)
    del ends
    masks = {}
    for q in (1, 30, 42):
        keep = mapq >= q
        idx = np.flatnonzero(keep)
        first = first_of_runs(ch[idx], left[idx], span[idx])
        dedup = np.zeros(ch.size, dtype=bool)
        dedup[idx[first]] = True
        masks[f"q{q}_dedup"] = dedup
        if q == 30:
            masks["q30_all"] = keep
        rec[f"n_q{q}"] = int(keep.sum())
        rec[f"n_q{q}_dedup"] = int(dedup.sum())
    base = masks["q30_dedup"]
    masks["q30_dedup_lt150"] = base & (span < 150)
    masks["q30_dedup_150to300"] = base & (span >= 150) & (span <= 300)
    masks["q30_dedup_gt300"] = base & (span > 300)
    midbin = (left + span // 2) // BIN
    bounds = np.searchsorted(ch, np.arange(1, 21))  # ch is sorted: chromosome k occupies [bounds[k-1], bounds[k])
    rows = []
    for v in VARIANTS:
        m = masks[v]
        rec[f"n_{v}"] = int(m.sum())
        tot = {s: np.zeros(n, dtype=np.int64) for s, n in NCODE.items()}
        for k in range(1, 20):
            lo, hi = bounds[k - 1], bounds[k]
            b = midbin[lo:hi][m[lo:hi]]
            c = f"chr{k}"
            b = np.minimum(b, SCHEME[("main", c)].size - 1)
            for s, n in NCODE.items():
                tot[s] += np.bincount(SCHEME[(s, c)][b], minlength=n)
        for s, n in NCODE.items():
            if tot[s].sum() != rec[f"n_{v}"]:
                raise RuntimeError(f"{srr} {v} {s}: counts do not sum to fragment total")
            nz = np.flatnonzero(tot[s])
            rows += [(v, s, int(i), int(tot[s][i])) for i in nz]
    out = pd.DataFrame(rows, columns=["variant", "scheme", "code", "count"])
    out.insert(0, "srr", srr)
    out.insert(0, "mapping", mapping)
    out.to_csv(Path(outdir) / f"{mapping}_{srr}.tsv.gz", sep="\t", index=False)
    (Path(outdir) / f"{mapping}_{srr}.json").write_text(json.dumps(rec, indent=1))
    print(json.dumps({k: rec[k] for k in ["mapping", "srr", "n_all", "n_q30", "n_q30_dedup"]}), file=sys.stderr, flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", nargs="+", required=True, help="mapping:SRR, e.g. lab:SRR37101575 full:SRR37101575")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--territory", action="store_true", help="also write territory.tsv (bins per code)")
    a = ap.parse_args()
    Path(a.outdir).mkdir(parents=True, exist_ok=True)
    load_schemes()
    if a.territory:
        territory().to_csv(Path(a.outdir) / "territory.tsv", sep="\t", index=False)
    # Sequential within a process: /dev/shm is read-only here, so multiprocessing locks fail.
    # Parallelism comes from launching several processes on disjoint job lists.
    for j in a.jobs:
        count_library((j.split(":")[0], j.split(":")[1], a.outdir))


if __name__ == "__main__":
    main()
