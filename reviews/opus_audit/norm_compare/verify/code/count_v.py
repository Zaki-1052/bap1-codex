# research/reviews/opus_audit/norm_compare/verify/code/count_v.py
"""Independent counting pass for the norm_compare verification.

Reads fragment parquets directly (does not use the unit's scratch counts or matrices) and writes one
npz per library to the verify scratch folder:
  N            readable midpoints (adult: MAPQ>=30, unique on ch/left/span, midpoint left+span//2,
               label != unreadable; ESC: all fragments, midpoint left+(span-1)//2, 'esc' mask bit clear)
  cls          counts per control-defined class (8 classes of labels_50bp.npz; ESC labels for ESC)
  ovl          adult DiffBind H2AK119ub overlay counts (0 none, 1 up, 2 down, 3 invariant)
  hox          readable midpoints in the four Hox clusters
  far100       readable quiet midpoints > 100 kb from any control peak (adult: peak BEDs; ESC: core classes)
  b10k, b100k, b1k   readable midpoint counts in fixed genome bins (autosomes concatenated)
  peaks        midpoint counts in the mark's consensus peak set (adult only)
  cov_p99      (adult H2AK119ub only) 50 bp fragment-overlap coverage vector saved separately as .npy
Usage: python count_v.py <system> <mark> <run_accession> <name>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
OUT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/counts")
LAB_ADULT = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
LAB_ESC = Path("/data2/codex/work/scratch/opus/esc_control/esc_labels_50bp.npz")
EPI = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
CTRL_PEAKS = [EPI / f for f in ["K27me3_ctrl.bed", "K27ac_ctrl.bed", "K4me3_ctrl.bed", "ATAC_ctrl.bed", "K119ub_ctrl.bed"]]
HOX = Path("/data2/codex/research/investigations/ub_composition/other_assays/results/hox_regions.tsv")
PEAKS = {"H2AK119ub": [f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed" for k in ["up", "down", "invariant"]],
         "H3K27ac": [f"/data2/codex/repos/early-modality/data/fullpeak/K27ac_fullpeak_{k}.bed" for k in ["up", "down", "invariant"]],
         "H3K27me3": [f"/data2/codex/repos/early-modality/data/fullpeak/K27me3_fullpeak_{k}.bed" for k in ["up", "down", "invariant"]]}
DIRS = {"H2AK119ub": "/data2/codex/work/retained/fragments", "H3K27ac": "/data2/codex/work/retained/fragments",
        "H3K27me3": "/data2/codex/work/retained/opus/fragments_me3_adult"}
ESC_DIR = "/data2/codex/work/retained/polycomb/conway/full/aligned"
FAR = 100_000 // BIN


def read_bed(p):
    d = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"], dtype={0: str}, comment="#")
    return d[d.c.isin(CHROMS)]


def dilate(mask, w):
    cs = np.concatenate([[0], np.cumsum(mask.astype(np.int64))])
    i = np.arange(mask.size)
    return (cs[np.clip(i + w + 1, 0, mask.size)] - cs[np.clip(i - w, 0, mask.size)]) > 0


def main():
    system, mark, run, name = sys.argv[1:5]
    OUT.mkdir(parents=True, exist_ok=True)
    z = np.load(LAB_ADULT if system == "adult" else LAB_ESC)
    if system == "adult":
        t = pq.read_table(f"{DIRS[mark]}/{run}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
        n_loaded = len(t)
        t = t[(t.mapq >= 30) & (t.ch >= 1) & (t.ch <= 19)]
        key = (t.ch.to_numpy(np.uint64) << np.uint64(48)) | (t.left.to_numpy(np.uint64) << np.uint64(16)) | t.span.to_numpy(np.uint64)
        key = np.unique(key)
        ch = (key >> np.uint64(48)).astype(np.int64)
        left = ((key >> np.uint64(16)) & np.uint64(0xFFFFFFFF)).astype(np.int64)
        span = (key & np.uint64(0xFFFF)).astype(np.int64)
        mid = left + span // 2
    else:
        t = pq.read_table(f"{ESC_DIR}/{run}.parquet", columns=["ch", "left", "span"]).to_pandas()
        n_loaded = len(t)
        t = t[(t.ch >= 1) & (t.ch <= 19)]
        ch = t.ch.to_numpy(np.int64)
        left = t.left.to_numpy(np.int64)
        span = t.span.to_numpy(np.int64)
        mid = left + (span - 1) // 2
    n_kept = mid.size
    hox = pd.read_csv(HOX, sep="\t")
    peaks = None
    if system == "adult":
        pk = pd.concat([read_bed(p).assign(lab=Path(p).stem.split("_")[-1]) for p in PEAKS[mark]])
        pk = pk.sort_values(["c", "s"]).reset_index(drop=True)
        peaks = np.zeros(len(pk), dtype=np.int64)
    ctrlpk = pd.concat([read_bed(p) for p in CTRL_PEAKS]) if system == "adult" else None
    cls = np.zeros(8, dtype=np.int64)
    ovl = np.zeros(4, dtype=np.int64)
    nhox = 0
    nfar = 0
    b10, b100, b1 = [], [], []
    rf10, rf100 = [], []
    cov_parts = []
    for ci, c in enumerate(CHROMS):
        lab = z[f"lab_{c}"]
        nb = lab.size
        readable = (lab != 7) if system == "adult" else ((z[f"mask_{c}"] & 1) == 0)
        sel = ch == ci + 1
        m = mid[sel]
        b = np.minimum(m // BIN, nb - 1)
        rb = readable[b]
        b = b[rb]
        m = m[rb]
        cls += np.bincount(lab[b], minlength=8)[:8]
        if system == "adult":
            ovl += np.bincount(z[f"ovl_{c}"][b], minlength=4)
            core = np.zeros(nb, dtype=bool)
            d = ctrlpk[ctrlpk.c == c]
            s0 = d.s.to_numpy(np.int64) // BIN
            e0 = (d.e.to_numpy(np.int64) - 1) // BIN + 1
            diff = np.zeros(nb + 1, dtype=np.int64)
            np.add.at(diff, s0, 1)
            np.add.at(diff, np.minimum(e0, nb), -1)
            core = np.cumsum(diff[:-1]) > 0
        else:
            core = np.isin(lab, [3, 4, 5, 6])
        far = readable & np.isin(lab, [0, 1]) & ~dilate(core, FAR)
        nfar += int(far[b].sum())
        h = hox[hox.ch == ci + 1]
        for r in h.itertuples():
            nhox += int(((m >= r.start) & (m < r.end)).sum())
        # fixed bins on the readable midpoints; readable fraction per bin
        for size, lst, rfl in [(10_000, b10, rf10), (100_000, b100, rf100), (1000, b1, None)]:
            k = size // BIN
            nbin = (nb + k - 1) // k
            lst.append(np.bincount(b // k, minlength=nbin)[:nbin])
            if rfl is not None:
                pad = np.zeros(nbin * k, dtype=np.float32)
                pad[:nb] = readable
                rfl.append(pad.reshape(nbin, k).mean(axis=1))
        if peaks is not None:
            d = pk[pk.c == c]
            s = d.s.to_numpy(np.int64)
            e = d.e.to_numpy(np.int64)
            j = np.searchsorted(s, m, side="right") - 1
            ok = (j >= 0)
            ok[ok] = m[ok] < e[j[ok]]
            peaks[d.index.to_numpy()] += np.bincount(j[ok], minlength=len(d))[:len(d)]
        if system == "adult" and mark == "H2AK119ub":
            # fragment-overlap coverage on 50 bp bins (all kept fragments, readable or not)
            l0 = left[sel] // BIN
            l1 = (left[sel] + span[sel] - 1) // BIN + 1
            diff = np.zeros(nb + 1, dtype=np.int64)
            np.add.at(diff, np.minimum(l0, nb), 1)
            np.add.at(diff, np.minimum(l1, nb), -1)
            cov_parts.append(np.minimum(np.cumsum(diff[:-1]), 65535).astype(np.uint16))
    N = int(cls.sum())
    np.savez_compressed(OUT / f"{name}.npz", N=N, n_loaded=n_loaded, n_kept=n_kept, cls=cls, ovl=ovl, hox=nhox, far100=nfar,
                        b10k=np.concatenate(b10), b100k=np.concatenate(b100), b1k=np.concatenate(b1),
                        rf10k=np.concatenate(rf10), rf100k=np.concatenate(rf100),
                        peaks=peaks if peaks is not None else np.zeros(0, dtype=np.int64))
    if cov_parts:
        np.save(OUT / f"{name}_cov50.npy", np.concatenate(cov_parts))
    if peaks is not None and not (OUT / f"peaks_{mark}.tsv").exists():
        pk.to_csv(OUT / f"peaks_{mark}.tsv", sep="\t", index=False)
    print(name, system, mark, n_loaded, n_kept, N, int(nfar), int(nhox), cls.tolist(), flush=True)


if __name__ == "__main__":
    main()
