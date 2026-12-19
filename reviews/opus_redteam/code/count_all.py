# research/reviews/opus_redteam/code/count_all.py
"""One pass over each adult fragment parquet (unique, MAPQ>=30 unless stated), producing:

1. Per 1 Mb bin (autosomes): quiet fragments (label 0/1, *no* Cre/blacklist exclusion), quiet fragments
   with the investigator's Cre + blacklist exclusion, readable fragments, all unique fragments at any MAPQ,
   unique fragments with MAPQ<30, and quiet fragments split by length (<120, 120-250, >250 bp).
2. Per control H3K27ac element (temporal_order element ids, 19,105 elements): fragments with midpoint in
   the element body and in a 0-2 kb ring outside it (both sides), split by length class.
3. Library fragment-length histogram (10 bp bins, unique MAPQ>=30 autosomal).

Usage: python count_all.py <srr> <outdir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
MB = 1_000_000
CHROMS = [f"chr{i}" for i in range(1, 20)]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
FRAG = Path("/data2/codex/work/retained/fragments")
ELEM = Path("/data2/codex/research/investigations/temporal_order/results/element_effects.tsv.gz")
EXCL = [Path("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed"),
        Path("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")]
LEN_EDGES = [0, 120, 251, 10_000]          # classes: <120, 120-250, >250
LEN_NAMES = ["sub", "mono", "di"]
RING = 2000


def load_masks():
    z = np.load(LABELS)
    lab = {c: z[f"lab_{c}"] for c in CHROMS}
    qex = {c: ((lab[c] == 0) | (lab[c] == 1)).copy() for c in CHROMS}
    for p in EXCL:
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2])
        for c, s, e in b.itertuples(index=False):
            if c in qex:
                qex[c][s // BIN:(e - 1) // BIN + 1] = False
    return lab, qex


def load_elements():
    ids = pd.read_csv(ELEM, sep="\t", usecols=["id"]).id
    sp = ids.str.extract(r"^(chr\d+):(\d+)-(\d+)$")
    df = pd.DataFrame({"id": ids, "chrom": sp[0], "start": sp[1].astype(int), "end": sp[2].astype(int)})
    if df.chrom.isna().any():
        raise ValueError("unparsed element ids")
    return df


def in_intervals(sorted_mid, starts, ends):
    lo = np.searchsorted(sorted_mid, starts, side="left")
    hi = np.searchsorted(sorted_mid, ends, side="left")
    return hi - lo


def main(srr, outdir):
    outdir = Path(outdir)
    lab, qex = load_masks()
    el = load_elements()
    t = pq.read_table(FRAG / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t.drop_duplicates(["ch", "left", "span", "mapq"])
    uniq_any = t.drop_duplicates(["ch", "left", "span"])
    hi = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    rows = []
    erows = []
    hist = np.zeros(51, np.int64)
    for ci, c in enumerate(CHROMS):
        ch = ci + 1
        nb = lab[c].size
        nmb = nb * BIN // MB + 1
        a = uniq_any[uniq_any.ch == ch]
        mid_a = a.left.to_numpy(np.int64) + a.span.to_numpy(np.int64) // 2
        lowq = a.mapq.to_numpy() < 30
        all_mb = np.bincount(mid_a // MB, minlength=nmb)[:nmb]
        low_mb = np.bincount(mid_a[lowq] // MB, minlength=nmb)[:nmb]
        s = hi[hi.ch == ch]
        mid = s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2
        span = s.span.to_numpy(np.int64)
        b = np.minimum(mid // BIN, nb - 1)
        lb = lab[c][b]
        readable = lb != 7
        quiet = (lb == 0) | (lb == 1)
        qx = qex[c][b]
        hist += np.bincount(np.minimum(span // 10, 50), minlength=51)[:51]
        cls = np.digitize(span, LEN_EDGES[1:-1])  # 0,1,2
        d = {"chrom": c, "mb": np.arange(nmb),
             "all_anyq": all_mb, "lowq": low_mb,
             "readable": np.bincount(mid[readable] // MB, minlength=nmb)[:nmb],
             "quiet": np.bincount(mid[quiet] // MB, minlength=nmb)[:nmb],
             "quiet_excl": np.bincount(mid[qx] // MB, minlength=nmb)[:nmb],
             "active": np.bincount(mid[lb == 4] // MB, minlength=nmb)[:nmb]}
        for k, nm in enumerate(LEN_NAMES):
            sel = quiet & (cls == k)
            d[f"quiet_{nm}"] = np.bincount(mid[sel] // MB, minlength=nmb)[:nmb]
        rows.append(pd.DataFrame(d))
        # elements
        e = el[el.chrom == c]
        if len(e):
            order = np.argsort(mid)
            ms, cs = mid[order], cls[order]
            st, en = e.start.to_numpy(), e.end.to_numpy()
            out = {"id": e.id.to_numpy()}
            for k, nm in enumerate(LEN_NAMES):
                mk = ms[cs == k]
                body = in_intervals(mk, st, en)
                ring = in_intervals(mk, st - RING, en + RING) - body
                out[f"body_{nm}"] = body
                out[f"ring_{nm}"] = ring
            erows.append(pd.DataFrame(out))
    tot = pd.Series({"readable_total": int(sum(r.readable.sum() for r in rows)),
                     "quiet_total": int(sum(r.quiet.sum() for r in rows)),
                     **{f"readable_{nm}": 0 for nm in LEN_NAMES}})
    # readable totals by length class (for within-class shares)
    for ci, c in enumerate(CHROMS):
        s = hi[hi.ch == ci + 1]
        mid = s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2
        b = np.minimum(mid // BIN, lab[c].size - 1)
        r = lab[c][b] != 7
        cls = np.digitize(s.span.to_numpy(np.int64), LEN_EDGES[1:-1])
        for k, nm in enumerate(LEN_NAMES):
            tot[f"readable_{nm}"] += int((r & (cls == k)).sum())
    pd.concat(rows).assign(srr=srr).to_csv(outdir / f"mb_{srr}.tsv.gz", sep="\t", index=False)
    pd.concat(erows).assign(srr=srr).to_csv(outdir / f"elem_{srr}.tsv.gz", sep="\t", index=False)
    tot["srr"] = srr
    pd.DataFrame({"len_bin10": np.arange(51) * 10, "n": hist}).assign(srr=srr).to_csv(outdir / f"hist_{srr}.tsv", sep="\t", index=False)
    tot.to_frame().T.to_csv(outdir / f"tot_{srr}.tsv", sep="\t", index=False)
    print(srr, "done", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
