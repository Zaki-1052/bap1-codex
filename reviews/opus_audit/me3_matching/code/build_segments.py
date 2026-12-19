# research/reviews/opus_audit/me3_matching/code/build_segments.py
"""Partition the readable autosomal 50 bp bins into segments for the me3_matching audit.

A segment is a maximal run of adjacent bins that share the same class label (labels_50bp.npz,
the partition used by Opus O1), the same DiffBind overlay code (0 none, 1 ub-up, 2 ub-down,
3 ub-invariant) and the same control H3K27ac-peak bit. Segment sums therefore reproduce every
class x overlay cell of class_overlay.py exactly, and the H3K27ac bit lets the audit restrict
the "active" class to bins inside control H3K27ac consensus peaks.

Per segment it also records the fraction of bins inside each control consensus peak set
(H3K27ac, H3K4me3, ATAC, H3K27me3, H2AK119ub) and, for the active class, an element id
(maximal run of active-class bins regardless of overlay).

Outputs (scratch, large): binseg.npz  (per-chromosome int32 bin -> segment id, -1 unreadable)
                          segments.parquet
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BIN = 50
CHROMS = [f"chr{i}" for i in range(1, 20)]
LABELS = Path("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
EPI = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
PEAKS = {"ac": EPI / "K27ac_ctrl.bed", "k4": EPI / "K4me3_ctrl.bed", "atac": EPI / "ATAC_ctrl.bed",
         "me3": EPI / "K27me3_ctrl.bed", "ub": EPI / "K119ub_ctrl.bed"}
SCR = Path("/data2/codex/work/scratch/opus_audit/me3_matching")


def read_bed(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype={0: str})
    df = df[df.chrom.isin(CHROMS)]
    if df.empty:
        raise ValueError(path)
    return df


def paint(nb, starts, ends):
    """Same bin rule as composition.py: bins overlapped by [start, end)."""
    b0 = starts // BIN
    b1 = (ends - 1) // BIN + 1
    diff = np.zeros(nb + 1, dtype=np.int32)
    np.add.at(diff, np.minimum(b0, nb), 1)
    np.add.at(diff, np.minimum(b1, nb), -1)
    return np.cumsum(diff[:-1]) > 0


def main():
    z = np.load(LABELS)
    beds = {k: read_bed(v) for k, v in PEAKS.items()}
    segs, binseg = [], {}
    offset = 0
    elem_offset = 0
    for chrom in CHROMS:
        lab = z[f"lab_{chrom}"].astype(np.int16)
        ovl = z[f"ovl_{chrom}"].astype(np.int16)
        nb = lab.size
        m = {}
        for k, d in beds.items():
            dd = d[d.chrom == chrom]
            m[k] = paint(nb, dd.start.to_numpy(np.int64), dd.end.to_numpy(np.int64))
        readable = lab <= 6
        # consistency with the stored partition: active class = (ac|k4|atac) & ~me3 among readable bins
        act = (m["ac"] | m["k4"] | m["atac"]) & ~m["me3"] & readable
        if not np.array_equal(act, lab == 4):
            raise RuntimeError(f"{chrom}: repainted active mask differs from stored labels in {(act != (lab == 4)).sum()} bins")
        key = np.where(readable, lab * 8 + ovl * 2 + m["ac"].astype(np.int16), -1)
        change = np.flatnonzero(np.diff(key) != 0) + 1
        starts = np.concatenate([[0], change])
        ends = np.concatenate([change, [nb]])
        keep = key[starts] >= 0
        starts, ends = starts[keep], ends[keep]
        ids = np.arange(starts.size, dtype=np.int64) + offset
        lens = ends - starts
        # bin -> segment: segments tile the readable bins, so the owning segment is the last start <= bin
        pos = np.flatnonzero(readable)
        loc = np.searchsorted(starts, pos, side="right") - 1
        if not np.all(pos < ends[loc]):
            raise RuntimeError(f"{chrom}: readable bin outside its segment")
        sid = np.full(nb, -1, dtype=np.int32)
        sid[pos] = (loc + offset).astype(np.int32)
        binseg[chrom] = sid
        if int(lens.sum()) != pos.size:
            raise RuntimeError(f"{chrom}: segment lengths {lens.sum()} != readable bins {pos.size}")
        rec = pd.DataFrame({"seg": ids, "chrom": chrom, "b0": starts, "b1": ends, "n_bins": lens,
                            "lab": lab[starts], "ovl": ovl[starts], "acbit": m["ac"][starts].astype(np.int8)})
        local = loc
        for k in PEAKS:
            rec[f"frac_{k}"] = np.bincount(local, weights=m[k][pos].astype(float), minlength=starts.size) / lens
        # active elements: maximal runs of active-class bins regardless of overlay
        a = (lab == 4).astype(np.int8)
        d = np.diff(np.concatenate([[0], a, [0]]))
        es, ee = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        elem_of_bin = np.full(nb, -1, dtype=np.int64)
        for j, (s, e) in enumerate(zip(es, ee)):
            elem_of_bin[s:e] = elem_offset + j
        rec["element"] = elem_of_bin[starts]
        elem_offset += es.size
        offset += starts.size
        segs.append(rec)
        print(chrom, starts.size, "segments", es.size, "active elements", file=sys.stderr, flush=True)
    S = pd.concat(segs, ignore_index=True)
    SCR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(SCR / "binseg.npz", **binseg)
    S.to_parquet(SCR / "segments.parquet", index=False)
    print("total segments", len(S), file=sys.stderr)
    print(S.groupby(["lab", "ovl"]).n_bins.agg(["size", "sum"]).to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
