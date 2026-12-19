# research/reviews/opus_audit/norm_compare/code/count_pass.py
"""One pass over a library's fragments: every count the normalization methods need.

Fragment rules (identical to the Opus O1 composition analysis):
  adult: MAPQ >= 30, unique (ch, left, span), autosomes, midpoint = left + span // 2
  ESC:   all retained species-exclusive autosomal pairs (Astra's ChIP-Rx benchmark uses all),
         midpoint = left + (span - 1) // 2 (Astra's convention); --unique keeps non-duplicates only
Outputs SCRATCH/counts/{name}[_ds{frac}_s{seed}].npz with
  cls[8]        midpoints per class (index 7 = unreadable)
  ovl[4]        readable midpoints per DiffBind overlay (0 none, 1 up, 2 down, 3 invariant; adult only)
  hox, far100, far100_nodb   readable midpoints in the four Hox clusters / far masks
  bin1k         readable midpoints per 1 kb bin, chromosomes concatenated in CHROMS order
  peaks         midpoints (any readability) per consensus peak, in sorted peak order
and {name}..._cov50.npy: fragment coverage per 50 bp bin (uint16, clipped), all filtered fragments.
"""
import argparse
import gzip
import json
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from config import (BIN, CHROMS, COUNTS, ESC_PEAKS, HOX, LABELS_ADULT, LABELS_ESC, MASKS, PEAKS_ADULT,
                    all_libraries)


def chrom_sizes_bins(z):
    return {c: z[f"lab_{c}"].size for c in CHROMS}


def load_peaks(system, mark):
    if system == "adult":
        parts = []
        for k, p in PEAKS_ADULT[mark].items():
            d = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
            d["label"] = k
            parts.append(d)
        d = pd.concat(parts)
        d = d[d.chrom.isin(CHROMS)]
    else:
        # H3K36me2 (null control) has no useful peak calls; the H2AK119ub consensus serves as a fixed region set
        key = "ub" if mark in ("H2AK119ub", "input", "H3K36me2") else "tri"
        parts = []
        for p in ESC_PEAKS[key]:
            parts.append(pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                                     comment="#"))
        d = pd.concat(parts)
        d = d[d.chrom.isin(CHROMS)]
        # merge overlapping or touching intervals (union of WT and KO peak calls)
        merged = []
        for c, sub in d.groupby("chrom"):
            sub = sub.sort_values("start")
            s0, e0 = None, None
            for s, e in zip(sub.start.to_numpy(), sub.end.to_numpy()):
                if s0 is None:
                    s0, e0 = s, e
                elif s <= e0:
                    e0 = max(e0, e)
                else:
                    merged.append((c, s0, e0))
                    s0, e0 = s, e
            merged.append((c, s0, e0))
        d = pd.DataFrame(merged, columns=["chrom", "start", "end"])
        d["label"] = "consensus"
    d["ci"] = d.chrom.map({c: i for i, c in enumerate(CHROMS)})
    d = d.sort_values(["ci", "start"]).reset_index(drop=True)
    for c, sub in d.groupby("chrom"):
        if (sub.start.to_numpy()[1:] < sub.end.to_numpy()[:-1]).any():
            raise RuntimeError(f"overlapping peaks in {system} {mark} {c}")
    return d


def load_fragments(lib, unique_esc):
    if lib.system == "adult":
        t = pq.read_table(lib.path, columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[(t.mapq >= 30) & (t.ch >= 1) & (t.ch <= 19)]
        t = t.drop_duplicates(["ch", "left", "span"])
        mid = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
    else:
        t = pq.read_table(lib.path, columns=["ch", "left", "span", "duplicate"]).to_pandas()
        if len(t) != int(lib.autosomes):
            raise RuntimeError(f"{lib.name}: {len(t)} rows != {lib.autosomes} in conway_ev_scales.tsv")
        if unique_esc:
            t = t[~t.duplicate]
        mid = t.left.to_numpy(np.int64) + (t.span.to_numpy(np.int64) - 1) // 2
    return t.ch.to_numpy(np.int64), t.left.to_numpy(np.int64), t.span.to_numpy(np.int64), mid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--downsample", type=float, default=None, help="keep each fragment with this probability")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--unique-esc", action="store_true")
    ap.add_argument("--tag", default=None, help="explicit output suffix (overrides the automatic one)")
    a = ap.parse_args()
    libs = all_libraries(include_k36=True).set_index("name")
    lib = libs.loc[a.name]
    lib = lib.copy()
    lib["name"] = a.name
    z = np.load(LABELS_ADULT if lib.system == "adult" else LABELS_ESC)
    mk = np.load(MASKS / f"{lib.system}.npz")
    nbins = chrom_sizes_bins(z)
    ch, left, span, mid = load_fragments(lib, a.unique_esc)
    n_loaded = ch.size
    if a.downsample is not None:
        rng = np.random.default_rng(a.seed)
        keep = rng.random(ch.size) < a.downsample
        ch, left, span, mid = ch[keep], left[keep], span[keep], mid[keep]
    peaks = load_peaks(lib.system, lib.mark)
    hox = pd.read_csv(HOX, sep="\t")
    cls = np.zeros(8, np.int64)
    ovl = np.zeros(4, np.int64)
    n_hox = n_far = n_far_nodb = 0
    bin1k, cov_parts = [], []
    pk_counts = np.zeros(len(peaks), np.int64)
    for i, c in enumerate(CHROMS):
        sel = ch == i + 1
        m = mid[sel]
        b = m // BIN
        nb = nbins[c]
        if b.size and b.max() >= nb:
            raise RuntimeError(f"{a.name} {c}: midpoint beyond chromosome")
        lab = z[f"lab_{c}"][b].astype(np.int64)
        readable = mk[f"readable_{c}"][b]
        lab = np.where(readable, lab, 7)
        cls += np.bincount(lab, minlength=8)
        if lib.system == "adult":
            ovl += np.bincount(z[f"ovl_{c}"][b][readable], minlength=4)
        n_far += int(mk[f"far100_{c}"][b].sum())
        n_far_nodb += int(mk[f"far100_nodb_{c}"][b].sum())
        for r in hox[hox.ch == i + 1].itertuples():
            n_hox += int(((m >= r.start) & (m < r.end) & readable).sum())
        n1k = (nb * BIN + 999) // 1000
        bin1k.append(np.bincount(m[readable] // 1000, minlength=n1k).astype(np.uint32))
        # 50 bp fragment coverage: each fragment counts once in every bin it overlaps
        l, s = left[sel], span[sel]
        b0 = l // BIN
        b1 = np.minimum((l + s - 1) // BIN + 1, nb)
        diff = np.bincount(b0, minlength=nb + 1)[:nb + 1] - np.bincount(b1, minlength=nb + 1)[:nb + 1]
        cov = np.cumsum(diff[:nb])
        cov_parts.append(np.minimum(cov, 65535).astype(np.uint16))
        p = peaks[peaks.chrom == c]
        if len(p):
            st, en = p.start.to_numpy(np.int64), p.end.to_numpy(np.int64)
            j = np.searchsorted(st, m, side="right") - 1
            inside = (j >= 0) & (m < en[np.maximum(j, 0)])
            pk_counts[p.index.to_numpy()] += np.bincount(j[inside], minlength=len(p))
    sfx = "" if a.downsample is None else f"_ds{a.downsample:g}_s{a.seed}"
    sfx += "_unique" if a.unique_esc else ""
    if a.tag is not None:
        sfx = a.tag
    COUNTS.mkdir(parents=True, exist_ok=True)
    out = COUNTS / f"{a.name}{sfx}"
    meta = dict(name=a.name, system=lib.system, mark=lib.mark, run=lib.run, unit=lib.unit, genotype=lib.genotype,
                n_loaded=int(n_loaded), n_kept=int(ch.size), n_readable=int(cls[:7].sum()),
                downsample=a.downsample, seed=a.seed, unique_esc=a.unique_esc, n_peaks=len(peaks))
    np.savez(str(out) + ".npz", cls=cls, ovl=ovl, hox=np.int64(n_hox), far100=np.int64(n_far),
             far100_nodb=np.int64(n_far_nodb), bin1k=np.concatenate(bin1k), peaks=pk_counts,
             meta=json.dumps(meta))
    np.save(str(out) + "_cov50.npy", np.concatenate(cov_parts))
    if a.downsample is None and not a.unique_esc and a.tag is None:
        peaks.to_csv(COUNTS / f"peaks_{lib.system}_{lib.mark}.tsv", sep="\t", index=False)
    print(json.dumps({**meta, "cls": cls.tolist(), "ovl": ovl.tolist(), "hox": n_hox, "far100": n_far,
                      "far100_nodb": n_far_nodb}), flush=True)


if __name__ == "__main__":
    main()
