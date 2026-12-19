# research/reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/code/hic_check.py
"""Verifier's independent Hi-C check (mariner_env hicstraw), different proxy from the auditor.

(1) Bap1 core vs flank contact ends at 1 kb, observed/NONE, partner anywhere on chr14 at
    >= 50 kb from the bin (auditor: partner within 10 Mb and outside the 25 kb block), and
    separately partners on all other autosomes (trans). Core bins 31,254,000-31,256,000 only
    (excludes the third bin, which is partly intron 12); flank = 10 kb on each side, leaving
    1 kb gaps: [31,243,000, 31,253,000) and [31,258,000, 31,268,000).
    Retention = (core/flank) / pooled (core/flank) of the other controls of that stage.
(2) Atoh1 x Math1-Cre insertion trans contacts at 5 kb: chr6 64,715,000-64,745,000 by
    chr8 49,560,000-49,935,000 (auditor's windows), plus a different off-target control:
    the same chr6 window against chr8 54,560,000-54,935,000 (5 Mb away on chr8).
"""
import os
import sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import hicstraw

DIRS = {"adult": "/data2/rs_256/hic/GENOVA/hic/adult_reps", "P13": "/data2/rs_256/hic/GENOVA/hic/P13_reps"}
LIBS = ["ctrl_M1", "ctrl_M2", "ctrl_M3", "mut_M1", "mut_M2", "mut_M3"]
CORE = (31254000, 31256000)       # bins starting here, last bin start 31,255,000
FLANK = [(31243000, 31253000), (31258000, 31268000)]
MIN_DIST = 50000


def cis_ends(h, chrom_len):
    mzd = h.getMatrixZoomData("chr14", "chr14", "observed", "NONE", "BP", 1000)
    lo, hi = 31243000, 31268000
    recs = mzd.getRecords(lo, hi - 1, 0, chrom_len - 1)
    core = flank = 0.0
    for r in recs:
        x, y, v = r.binX, r.binY, r.counts
        if np.isnan(v):
            continue
        for a, b in ((x, y), (y, x)):
            if lo <= a < hi and abs(b - a) >= MIN_DIST:
                if CORE[0] <= a < CORE[1]:
                    core += v
                elif any(s <= a < e for s, e in FLANK):
                    flank += v
            if x == y:
                break
    return core, flank


def trans_ends(h, chroms):
    core = flank = 0.0
    for c in chroms:
        a_, b_ = ("chr14", c) if int(c[3:]) > 14 else (c, "chr14")
        mzd = h.getMatrixZoomData(a_, b_, "observed", "NONE", "BP", 1000)
        clen = chroms[c]
        if a_ == "chr14":
            recs = mzd.getRecords(31243000, 31267999, 0, clen - 1)
            pos = [r.binX for r in recs]
        else:
            recs = mzd.getRecords(0, clen - 1, 31243000, 31267999)
            pos = [r.binY for r in recs]
        for p, r in zip(pos, recs):
            v = r.counts
            if np.isnan(v):
                continue
            if CORE[0] <= p < CORE[1]:
                core += v
            elif any(s <= p < e for s, e in FLANK):
                flank += v
    return core, flank


def transgene(h):
    tz = h.getMatrixZoomData("chr6", "chr8", "observed", "NONE", "BP", 5000)
    tot = sum(r.counts for r in tz.getRecords(64715000, 64744999, 49560000, 49934999) if not np.isnan(r.counts))
    ctl = sum(r.counts for r in tz.getRecords(64715000, 64744999, 54560000, 54934999) if not np.isnan(r.counts))
    return tot, ctl


rows = []
for stage, d in DIRS.items():
    for lib in LIBS:
        h = hicstraw.HiCFile(f"{d}/{lib}.hic")
        lens = {c.name: c.length for c in h.getChromosomes()}
        autos = {f"chr{i}": lens[f"chr{i}"] for i in range(1, 20) if i != 14}
        cc, cf = cis_ends(h, lens["chr14"])
        tc, tf = trans_ends(h, autos)
        tg, tgc = transgene(h)
        rows.append((stage, lib, cc, cf, tc, tf, tg, tgc))
        print(stage, lib, cc, cf, tc, tf, tg, tgc, flush=True)

print("\nstage\tlibrary\tcis_core\tcis_flank\tcis_retention\ttrans_core\ttrans_flank\ttrans_retention\tatoh1_x_chr8ins\tatoh1_x_chr8_offtarget")
out = []
for stage in DIRS:
    g = [r for r in rows if r[0] == stage]
    for r in g:
        refs = [q for q in g if q[1].startswith("ctrl") and q[1] != r[1]]
        cr = (r[2] / r[3]) / (sum(q[2] for q in refs) / sum(q[3] for q in refs))
        trr = (r[4] / r[5]) / (sum(q[4] for q in refs) / sum(q[5] for q in refs)) if r[5] > 0 else float("nan")
        line = f"{stage}\t{r[1]}\t{r[2]:.0f}\t{r[3]:.0f}\t{cr:.4f}\t{r[4]:.0f}\t{r[5]:.0f}\t{trr:.4f}\t{r[6]:.0f}\t{r[7]:.0f}"
        print(line)
        out.append(line)
with open(sys.argv[1], "w") as fh:
    fh.write("stage\tlibrary\tcis_core\tcis_flank\tcis_retention\ttrans_core\ttrans_flank\ttrans_retention\tatoh1_x_chr8ins\tatoh1_x_chr8_offtarget\n")
    fh.write("\n".join(out) + "\n")
