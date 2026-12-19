# research/reviews/opus_audit/align_filters/code/count_filters.py
"""One pass per fragment library: counts under a grid of read filters.

Filters (pair MAPQ = minimum of the two mates, the rule that a per-read filter such as DiffBind's
mapqFilter imposes on a pair):
  F0    all proper pairs, duplicates kept            (lab peaks and bigWig tracks)
  Q10   pair MAPQ >= 10, duplicates kept
  Q15   pair MAPQ >= 15, duplicates kept            (DiffBind 3 default mapQCth, see README)
  Q30   pair MAPQ >= 30, duplicates kept
  D     all MAPQ, coordinate duplicates collapsed  (chrom, left, span)
  Q10D, Q15D, Q30D   MAPQ filter then collapse      (Q30D = Opus composition primary)
  L30   pair MAPQ < 30 only, duplicates kept        (where the removed reads go)
  L10   pair MAPQ < 10 only, duplicates kept

Outputs (TSV, one set per library, in OUTDIR):
  classes_<lib>.tsv   setting x {8 chromatin classes of labels_50bp.npz, DiffBind overlay up/down/inv,
                      autosomal total, all-chromosome total}
  mb_<lib>.tsv.gz     setting x 1 Mb bin: quiet fragments (classes 0+1, Cre artifact + lab blacklist
                      excluded, as in ub_composition/specific/code/regional_maps.py) and readable totals
  qc_<lib>.tsv        span histogram (10 bp bins), MAPQ fractions, duplicate fraction
Usage: python count_filters.py PARQUET LIBNAME OUTDIR {public|lab}
  public: Astra/Opus realigned parquets, column `mapq` already the pair minimum
  lab:    this unit's extract_pairs.py parquets, columns mq1, mq2
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
MB = 1_000_000
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
EXCL = [Path("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"),
        Path("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")]
SETTINGS = {"F0": (0, 255, False), "Q10": (10, 255, False), "Q15": (15, 255, False), "Q30": (30, 255, False),
            "D": (0, 255, True), "Q10D": (10, 255, True), "Q15D": (15, 255, True), "Q30D": (30, 255, True),
            "L30": (0, 29, False), "L10": (0, 9, False)}
MB_SETTINGS = ["F0", "Q10", "Q15", "Q30", "D", "Q30D", "L30"]


def masks():
    z = np.load(LABELS)
    lab = {c: z[f"lab_{c}"] for c in CHROMS}
    ovl = {c: z[f"ovl_{c}"] for c in CHROMS}
    quiet = {c: ((lab[c] == 0) | (lab[c] == 1)).copy() for c in CHROMS}
    for p in EXCL:
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2])
        for c, s, e in b.itertuples(index=False):
            if c in quiet:
                quiet[c][s // BIN:(e - 1) // BIN + 1] = False
    return lab, ovl, quiet


def main(path, lib, outdir, kind):
    t0 = time.time()
    outdir = Path(outdir)
    lab, ovl, quiet = masks()
    if kind == "public":
        t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
        mq = t.mapq.to_numpy()
    elif kind == "lab":
        t = pq.read_table(path, columns=["ch", "left", "span", "mq1", "mq2"]).to_pandas()
        mq = np.minimum(t.mq1.to_numpy(), t.mq2.to_numpy())
    else:
        raise SystemExit(f"unknown kind {kind}")
    ch = t.ch.to_numpy().astype(np.int64)
    left = t.left.to_numpy().astype(np.int64)
    span = t.span.to_numpy().astype(np.int64)
    n_all = len(t)
    del t
    key = (ch << 44) | (left << 16) | span
    order = np.argsort(key, kind="stable")
    ks = key[order]
    same_as_prev = np.r_[False, ks[1:] == ks[:-1]]
    # QC
    auto = ch <= 19
    qc = {"lib": lib, "n_pairs_all_chrom": n_all, "n_pairs_autosomal": int(auto.sum()),
          "frac_mapq_lt10": float((mq[auto] < 10).mean()), "frac_mapq_lt15": float((mq[auto] < 15).mean()),
          "frac_mapq_lt30": float((mq[auto] < 30).mean()), "frac_mapq_eq0": float((mq[auto] == 0).mean()),
          "dup_frac_allmapq": float(same_as_prev[auto[order]].mean()),
          "span_max": int(span.max()), "frac_span_ge450": float((span[auto] >= 450).mean()),
          "frac_span_lt120": float((span[auto] < 120).mean()), "median_span": float(np.median(span[auto]))}
    hist = np.bincount(np.minimum(span[auto] // 10, 60), minlength=61)
    cls_rows, mb_rows = [], []
    for name, (qlo, qhi, dedup) in SETTINGS.items():
        sel_sorted = (mq[order] >= qlo) & (mq[order] <= qhi)
        if dedup:
            ksel = ks[sel_sorted]
            first = np.r_[True, ksel[1:] != ksel[:-1]]
            idx = order[sel_sorted][first]
        else:
            idx = order[sel_sorted]
        c_all = idx.size
        c_auto = 0
        cls = np.zeros(len(CLASSES), np.int64)
        ov = np.zeros(4, np.int64)
        sub_ch = ch[idx]
        mid_all = left[idx] + span[idx] // 2
        for ci, c in enumerate(CHROMS):
            m = sub_ch == ci + 1
            mid = mid_all[m]
            c_auto += mid.size
            b = np.minimum(mid // BIN, lab[c].size - 1)
            lb = lab[c][b]
            cls += np.bincount(lb, minlength=len(CLASSES))
            ov += np.bincount(ovl[c][b], minlength=4)
            if name in MB_SETTINGS:
                nmb = lab[c].size * BIN // MB + 1
                q = quiet[c][b]
                mb_rows.append(pd.DataFrame({"setting": name, "chrom": c, "mb": np.arange(nmb),
                                             "quiet": np.bincount(mid[q] // MB, minlength=nmb)[:nmb],
                                             "readable": np.bincount(mid[lb != 7] // MB, minlength=nmb)[:nmb],
                                             "all": np.bincount(mid // MB, minlength=nmb)[:nmb]}))
        row = {"lib": lib, "setting": name, "n_all_chrom": int(c_all), "n_autosomal": int(c_auto)}
        row.update({f"n_{k}": int(cls[i]) for i, k in enumerate(CLASSES)})
        row.update({"n_ov_up": int(ov[1]), "n_ov_down": int(ov[2]), "n_ov_invariant": int(ov[3])})
        cls_rows.append(row)
    pd.DataFrame(cls_rows).to_csv(outdir / f"classes_{lib}.tsv", sep="\t", index=False)
    pd.concat(mb_rows).assign(lib=lib).to_csv(outdir / f"mb_{lib}.tsv.gz", sep="\t", index=False)
    q = pd.DataFrame([qc])
    for i, v in enumerate(hist):
        q[f"h{i * 10}"] = int(v)
    q.to_csv(outdir / f"qc_{lib}.tsv", sep="\t", index=False)
    print(f"{lib} done {time.time() - t0:.0f}s pairs={n_all}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
