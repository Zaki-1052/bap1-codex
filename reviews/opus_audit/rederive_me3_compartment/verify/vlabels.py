# research/reviews/opus_audit/rederive_me3_compartment/verify/vlabels.py
"""Verifier's own 50 bp annotation of chr1-19, written without reusing Opus's or the auditor's code.

Per bin: class code (0 quiet, 1 me3_only, 2 active, 3 other readable [bivalent, ub_other, flank],
4 unreadable), DiffBind overlay (0 none, 1 up, 2 down, 3 invariant; priority up>down>invariant),
distance stratum to the nearest merged control H3K27ac interval from the bin centre
(0 inside, 1 <5 kb, 2 5-20, 3 20-100, 4 100-500, 5 >500 kb; Opus's strata), and control adult PC1
quintile under two conventions: qu = unweighted quintiles over the 25 kb PC1 bins (as Opus);
qt = quintiles weighted by readable 50 bp territory, PC1 == 0 excluded (as the auditor's primary).
5 = no PC1. Also stores merged interval arrays for an exact-midpoint check of part (a).

Readable = >= 50% non-N bases in the lab hard-masked mm10 (pysam fetch) and not touching mm10_gaps.bed.
Flank = within 100 bins (5 kb) of any bin touching a me3/act/ub control interval (scipy maximum_filter1d).
Usage: python vlabels.py OUT.npz
"""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pysam
from scipy.ndimage import maximum_filter1d

BIN = 50
CH = [f"chr{i}" for i in range(1, 20)]
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/"
PK = {k: EPI + f for k, f in [("me3", "K27me3_ctrl.bed"), ("ac", "K27ac_ctrl.bed"), ("k4", "K4me3_ctrl.bed"),
                               ("atac", "ATAC_ctrl.bed"), ("ub", "K119ub_ctrl.bed")]}
DB = "/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{}.bed"
GAPS = "/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed"
FA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
PC1 = "/data2/codex/work/retained/contacts/pc1_bins.parquet"


def bed(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"], dtype={0: str})
    return {c: g[["s", "e"]].to_numpy(np.int64) for c, g in d[d.c.isin(CH)].groupby("c")}


def merged(iv):
    """Merge half-open intervals; returns sorted starts and ends."""
    if iv is None or len(iv) == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    iv = iv[np.argsort(iv[:, 0], kind="stable")]
    s, e = iv[:, 0], np.maximum.accumulate(iv[:, 1])
    new = np.ones(len(s), bool)
    new[1:] = s[1:] > e[:-1]          # touching or overlapping intervals are merged
    return s[new], np.maximum.reduceat(iv[:, 1], np.flatnonzero(new))


def bins_touched(iv, nb):
    """Boolean per bin: overlaps any interval by >= 1 bp."""
    m = np.zeros(nb, bool)
    if iv is None or len(iv) == 0:
        return m
    s, e = merged(iv)
    b0, b1 = s // BIN, (e - 1) // BIN          # inclusive bin range
    diff = np.zeros(nb + 1, np.int64)
    np.add.at(diff, np.minimum(b0, nb), 1)
    np.add.at(diff, np.minimum(b1 + 1, nb), -1)
    return np.cumsum(diff[:-1]) > 0


def main(out):
    t0 = datetime.now(timezone.utc)
    print("start", t0.isoformat(), flush=True)
    peaks = {k: bed(v) for k, v in PK.items()}
    dbs = {k: bed(DB.format(k)) for k in ["up", "down", "invariant"]}
    gaps = bed(GAPS)
    fa = pysam.FastaFile(FA)
    pc = pd.read_parquet(PC1, columns=["chrom", "start", "end", "adult_ctrl"])
    pc = pc[pc.chrom.isin(CH)].reset_index(drop=True)
    # unweighted quintiles over 25 kb bins, right-closed like pd.qcut
    cu = np.quantile(pc.adult_ctrl.to_numpy(), [0.2, 0.4, 0.6, 0.8])
    res = {}
    pcidx = {}
    for c in CH:
        L = fa.get_reference_length(c)
        nb = (L + BIN - 1) // BIN
        seq = np.frombuffer(fa.fetch(c).encode("ascii"), np.uint8)
        assert seq.size == L, c
        notn = ~((seq == 78) | (seq == 110))
        pad = np.zeros(nb * BIN, bool)
        pad[:L] = notn
        nonN = pad.reshape(nb, BIN).sum(1)
        blen = np.full(nb, BIN)
        blen[-1] = L - (nb - 1) * BIN
        readable = (nonN / blen >= 0.5) & ~bins_touched(gaps.get(c), nb)
        m = {k: bins_touched(peaks[k].get(c), nb) for k in PK}
        act = m["ac"] | m["k4"] | m["atac"]
        core = m["me3"] | act | m["ub"]
        near = maximum_filter1d(core.astype(np.uint8), size=201, mode="constant", cval=0) > 0
        cls = np.full(nb, 0, np.uint8)
        cls[near | core] = 3
        cls[m["me3"] & ~act] = 1
        cls[act & ~m["me3"]] = 2
        cls[~readable] = 4
        ovl = np.zeros(nb, np.uint8)
        for code, k in [(3, "invariant"), (2, "down"), (1, "up")]:
            ovl[bins_touched(dbs[k].get(c), nb)] = code
        # distance from bin centre to nearest merged H3K27ac interval
        s, e = merged(peaks["ac"].get(c))
        cen = np.arange(nb, dtype=np.int64) * BIN + BIN // 2
        j = np.searchsorted(s, cen, side="right") - 1       # last interval starting <= cen
        jj = np.clip(j, 0, len(s) - 1)
        inside = (j >= 0) & (cen < e[jj])
        dleft = np.where(j >= 0, cen - e[jj], np.inf)
        jr = np.clip(j + 1, 0, len(s) - 1)
        dright = np.where(j + 1 < len(s), s[jr] - cen, np.inf)
        d = np.minimum(np.abs(dleft), np.abs(dright))
        d[inside] = 0
        dist = np.select([d < 1, d < 5000, d < 20000, d < 100000, d < 500000], [0, 1, 2, 3, 4], 5).astype(np.uint8)
        # PC1 value per 50 bp bin
        sub = pc[pc.chrom == c]
        val = np.full(nb, np.nan)
        for s0, e0, v in zip(sub.start.to_numpy(), sub.end.to_numpy(), sub.adult_ctrl.to_numpy()):
            val[s0 // BIN:min(e0 // BIN, nb)] = v
        qu = np.where(np.isnan(val), 5, np.searchsorted(cu, val, side="left")).astype(np.uint8)
        res[c] = dict(cls=cls, ovl=ovl, dist=dist, qu=qu, val=val)
        for k in ["ac", "k4", "atac", "me3"]:
            res[c]["iv_" + k] = np.stack(merged(peaks[k].get(c)), 1)
        for k in ["up", "down", "invariant"]:
            res[c]["iv_" + k] = np.stack(merged(dbs[k].get(c)), 1)
        print(c, nb, "readable", int((cls != 4).sum()), flush=True)
    # territory-weighted quintile cut-points over readable 50 bp bins with PC1 present and != 0
    allv = np.concatenate([res[c]["val"][(res[c]["cls"] != 4)] for c in CH])
    allv = allv[~np.isnan(allv) & (allv != 0)]
    allv.sort()
    ct = allv[(np.ceil(np.array([0.2, 0.4, 0.6, 0.8]) * allv.size) - 1).astype(int)]
    print("unweighted cuts", cu.round(4), "territory-weighted cuts", ct.round(4), flush=True)
    save = {"cuts_unweighted": cu, "cuts_territory": ct}
    for c in CH:
        v = res[c].pop("val")
        res[c]["qt"] = np.where(np.isnan(v) | (v == 0), 5, np.searchsorted(ct, v, side="left")).astype(np.uint8)
        for k, a in res[c].items():
            save[f"{k}__{c}"] = a
    np.savez_compressed(out, **save)
    print("end", datetime.now(timezone.utc).isoformat(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
