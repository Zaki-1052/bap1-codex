# research/reviews/opus_audit/norm_literature/verify/code/background_bins.py
"""Minimal check for finding NL2: what per-library scale does DiffBind/csaw-style
background-bin normalization (15 kb and 10 kb non-overlapping bins) imply for the 12 adult
H2AK119ub CUT&RUN libraries, relative to the depth (share) scale?

x_bg is the log2 mutant/control ratio of total reads per genome that the background scale
asserts. Depth scale asserts 0; the lab percentile scale asserts about -0.28 (Opus O1).
If background bins were neutral for this mark, x_bg would be ~0 and class shares would be
unchanged by the choice. A non-zero x_bg shows the background scale makes its own
per-nucleus assumption (the typical large bin is unchanged per genome).

Inputs (read-only): public adult fragment parquet files (unique MAPQ>=30 autosomal
fragments, midpoints), Opus 50 bp class labels (code 7 = unreadable), public metadata.
Normalizations computed:
  RLE   DESeq2-style median-of-ratios across all 12 libraries (bins with all counts > 0)
  TMM   edgeR-style trimmed mean of M (30% M trim, 5% A trim, unweighted) of each mutant
        against its same-date control(s), on bins with both counts > 0
Output: TSV per library and per date; printed summary.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

FRAG_DIR = Path("/data2/codex/work/retained/fragments")
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
CHROMS = [f"chr{i}" for i in range(1, 20)]
UNREADABLE = 7
BIN50 = 50
CRE = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]


def bin_masks(labels, width):
    """Per chromosome: boolean array of eligible bins (>=50% readable, not in Cre regions)."""
    k = width // BIN50
    out = {}
    for c in CHROMS:
        lab = labels[c]
        n = lab.size // k
        readable = (lab[: n * k].reshape(n, k) != UNREADABLE).mean(axis=1)
        ok = readable >= 0.5
        for ch, s, e in CRE:
            if ch == c:
                ok[s // width: e // width + 1] = False
        out[c] = ok
    return out


def library_bins(srr, widths, nbins):
    t = pq.read_table(FRAG_DIR / f"{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    counts = {w: {} for w in widths}
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        if c not in CHROMS:
            continue
        mid = sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2
        for w in widths:
            b = np.minimum(mid // w, nbins[w][c] - 1)
            counts[w][c] = np.bincount(b, minlength=nbins[w][c])
    return counts


def tmm_factor(obs, ref, mtrim=0.30, atrim=0.05):
    """log2 TMM factor of obs relative to ref (unweighted), on bins with both > 0."""
    keep = (obs > 0) & (ref > 0)
    o, r = obs[keep] / obs.sum(), ref[keep] / ref.sum()
    m = np.log2(o / r)
    a = 0.5 * np.log2(o * r)
    lo_m, hi_m = np.quantile(m, [mtrim, 1 - mtrim])
    lo_a, hi_a = np.quantile(a, [atrim, 1 - atrim])
    sel = (m >= lo_m) & (m <= hi_m) & (a >= lo_a) & (a <= hi_a)
    return float(m[sel].mean())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    z = np.load(LABELS)
    labels = {c: z[f"lab_{c}"] for c in CHROMS}
    widths = [15000, 10000]
    nbins = {w: {c: labels[c].size * BIN50 // w + 1 for c in CHROMS} for w in widths}
    masks = {w: bin_masks(labels, w) for w in widths}
    meta = pd.read_csv(META, sep="\t", dtype=str)
    meta = meta[meta.public_name.str.match(r"^H2AK119ubLate(Ctrl|Mut)\d$")].copy()
    meta["genotype"] = np.where(meta.public_name.str.contains("Mut"), "mut", "ctrl")
    if len(meta) != 12:
        raise SystemExit(f"expected 12 adult H2AK119ub libraries, found {len(meta)}")
    vecs = {w: {} for w in widths}
    totals = {}
    for _, r in meta.iterrows():
        cb = library_bins(r.run_accession, widths, nbins)
        for w in widths:
            v = []
            for c in CHROMS:
                n = masks[w][c].size
                v.append(cb[w][c][:n][masks[w][c]])
            vecs[w][r.public_name] = np.concatenate(v)
        totals[r.public_name] = int(sum(cb[15000][c].sum() for c in CHROMS))
        print(r.public_name, r.collection_date, totals[r.public_name], flush=True)
    rows = []
    names = list(meta.public_name)
    for w in widths:
        M = np.vstack([vecs[w][n] for n in names]).astype(float)
        # depth scale = all readable eligible-bin reads; the 'share' denominators
        depth = M.sum(axis=1)
        pos = (M > 0).all(axis=0)
        logM = np.log(M[:, pos])
        geo = logM.mean(axis=0)
        sf = np.exp(np.median(logM - geo, axis=1))
        # x per library on the RLE scale relative to depth: log2((depth/sf)), centered later
        rle_log2 = np.log2(depth / sf)
        for i, n in enumerate(names):
            rows.append({"width": w, "library": n, "eligible_bin_reads": int(depth[i]), "rle_sf": sf[i],
                         "log2_depth_over_sf": rle_log2[i], "n_bins": int(M.shape[1]), "n_bins_allpos": int(pos.sum())})
    lib = pd.DataFrame(rows).merge(meta[["public_name", "collection_date", "genotype"]], left_on="library", right_on="public_name")
    date_rows = []
    for w in widths:
        sub = lib[lib.width == w]
        for d, g in sub.groupby("collection_date"):
            ctrl = g[g.genotype == "ctrl"]
            mut = g[g.genotype == "mut"]
            x_rle = mut.log2_depth_over_sf.mean() - ctrl.log2_depth_over_sf.mean()
            # TMM: each mutant against each same-date control; implied x = -logTMM
            tm = []
            for mn in mut.library:
                for cn in ctrl.library:
                    tm.append(tmm_factor(vecs[w][mn].astype(float), vecs[w][cn].astype(float)))
            # median bin log2 ratio (depth-normalized), mutant vs control pooled within date
            mo = sum(vecs[w][n] for n in mut.library).astype(float)
            co = sum(vecs[w][n] for n in ctrl.library).astype(float)
            keep = (mo > 0) & (co > 0)
            med = float(np.median(np.log2((mo[keep] / mo.sum()) / (co[keep] / co.sum()))))
            date_rows.append({"width": w, "date": d, "n_ctrl": len(ctrl), "n_mut": len(mut),
                              "x_rle": x_rle, "x_tmm": -float(np.mean(tm)), "median_bin_share_change": med,
                              "x_median": -med})
    dates = pd.DataFrame(date_rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    lib.to_csv(a.out.replace(".tsv", "_libraries.tsv"), sep="\t", index=False)
    dates.to_csv(a.out, sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(dates.to_string(index=False))
    print(dates.groupby("width")[["x_rle", "x_tmm", "x_median"]].agg(["mean", "min", "max"]).to_string())


if __name__ == "__main__":
    sys.exit(main())
