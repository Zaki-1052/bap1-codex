# research/investigations/ub_composition/verify/verify_composition.py
"""Independent reimplementation of the adult H2AK119ub territory-composition test.

Written without reading ../code/*.py or ../results/*. It assigns each deduplicated
fragment midpoint to one of seven genomic classes built by exact interval
arithmetic (no fixed bins) and computes, per collection date, the mean log2 share
of mutants minus the mean log2 share of controls.

Class definitions (control-only consensus peaks, chr1-19):
  A = K27ac_ctrl U K4me3_ctrl U ATAC_ctrl,  M = K27me3_ctrl,  Ub = K119ub_ctrl
  me3_only  = M - A
  bivalent  = M & A
  active    = A - M
  ub_other  = Ub - (M U A)
  flank     = (U expanded by 5,000 bp, clipped) - U, where U = M U A U Ub
  quiet_genic = remaining bases inside GENCODE vM25 gene spans
  quiet_inter = all other bases
The partition is built on the full chromosome and the excluded bases (assembly
gaps U runs of N >= 50 bp in the lab hard-masked mm10.fa) are removed last from
every class. Fragments whose midpoint lies in an excluded base are dropped.

Usage:
  python -I verify_composition.py --out <dir> --scratch <dir>
"""
import argparse
import gzip
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

pa.set_cpu_count(8)
pa.set_io_thread_count(8)

CHROMS = [f"chr{i}" for i in range(1, 20)]
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
GAPS = "/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed"
FASTA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
GENES = ("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/"
         "gencode.vM25.mouse.genes.annotation.bed.gz")
UB_UP = "/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed"
UB_DOWN = "/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_down.bed"
FRAG_DIR = "/data2/codex/work/retained/fragments"
NRUN_MIN = 50
FLANK = 5000

LIBRARIES = [  # (sample, SRR, genotype, collection date)
    ("Mut6", "SRR37101563", "mut", "2025-05-14"),
    ("Mut5", "SRR37101564", "mut", "2025-05-14"),
    ("Mut4", "SRR37101565", "mut", "2024-07-25"),
    ("Mut3", "SRR37101566", "mut", "2024-07-25"),
    ("Mut2", "SRR37101567", "mut", "2024-01-03"),
    ("Mut1", "SRR37101568", "mut", "2023-09-27"),
    ("Ctrl6", "SRR37101569", "ctrl", "2025-05-14"),
    ("Ctrl5", "SRR37101570", "ctrl", "2025-05-14"),
    ("Ctrl4", "SRR37101572", "ctrl", "2024-07-25"),
    ("Ctrl3", "SRR37101573", "ctrl", "2024-07-25"),
    ("Ctrl2", "SRR37101574", "ctrl", "2024-01-03"),
    ("Ctrl1", "SRR37101575", "ctrl", "2023-09-27"),
]
CLASSES = ["me3_only", "bivalent", "active", "ub_other", "flank",
           "quiet_genic", "quiet_inter"]
EXCLUDED = len(CLASSES)  # label code for gap / N-run bases


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def chrom_sizes():
    sizes = {}
    with open(FASTA + ".fai") as fh:
        for line in fh:
            name, length, offset, linebases, linewidth = line.split("\t")[:5]
            if name in CHROMS:
                sizes[name] = (int(length), int(offset), int(linebases), int(linewidth))
    missing = set(CHROMS) - set(sizes)
    if missing:
        sys.exit(f"missing chromosomes in fai: {missing}")
    return sizes


def merge(starts, ends):
    """Merge half-open intervals; touching intervals are joined."""
    if len(starts) == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    order = np.argsort(starts, kind="stable")
    s = np.asarray(starts, np.int64)[order]
    e = np.asarray(ends, np.int64)[order]
    run_end = np.maximum.accumulate(e)
    new = np.ones(len(s), bool)
    new[1:] = s[1:] > run_end[:-1]
    idx = np.flatnonzero(new)
    ms = s[idx]
    me = np.maximum.reduceat(e, idx)
    return ms, me


def read_bed(path, chrom_col_prefix="", header=False):
    df = pd.read_csv(path, sep="\t", header=None, skiprows=1 if header else 0,
                     usecols=[0, 1, 2], dtype={0: str, 1: np.int64, 2: np.int64})
    df.columns = ["chrom", "start", "end"]
    df["chrom"] = chrom_col_prefix + df["chrom"].astype(str)
    df = df[df["chrom"].isin(CHROMS)]
    if (df["end"] <= df["start"]).any():
        sys.exit(f"non-positive interval in {path}")
    return df


def bed_by_chrom(df):
    out = {}
    for c in CHROMS:
        sub = df[df["chrom"] == c]
        out[c] = merge(sub["start"].to_numpy(), sub["end"].to_numpy())
    return out


def n_runs(sizes):
    """Runs of N/n of length >= NRUN_MIN on each autosome, half-open 0-based."""
    out, counts = {}, {}
    with open(FASTA, "rb") as fh:
        for c in CHROMS:
            length, offset, linebases, linewidth = sizes[c]
            nlines = (length + linebases - 1) // linebases
            fh.seek(offset)
            raw = fh.read(length + nlines * (linewidth - linebases))
            a = np.frombuffer(raw, dtype=np.uint8)
            a = a[(a != 10) & (a != 13)]
            if len(a) < length:
                sys.exit(f"short sequence for {c}")
            a = a[:length]
            isn = (a == ord("N")) | (a == ord("n"))
            counts[c] = (int(isn.sum()), int((a == ord("n")).sum()))
            d = np.diff(np.concatenate(([0], isn.view(np.int8), [0])))
            st = np.flatnonzero(d == 1)
            en = np.flatnonzero(d == -1)
            keep = (en - st) >= NRUN_MIN
            out[c] = (st[keep].astype(np.int64), en[keep].astype(np.int64))
    return out, counts


def contains(starts, ends, pos):
    """Boolean: pos inside any merged half-open interval."""
    if len(starts) == 0:
        return np.zeros(len(pos), bool)
    i = np.searchsorted(starts, pos, side="right") - 1
    ok = i >= 0
    res = np.zeros(len(pos), bool)
    res[ok] = pos[ok] < ends[i[ok]]
    return res


def build_partition(sizes, sets):
    """Elementary segments labeled by class. Returns per-chrom (bounds, labels)."""
    part = {}
    for c in CHROMS:
        L = sizes[c][0]
        pts = [np.array([0, L], np.int64)]
        for s, e in sets.values():
            pts.append(s[c])
            pts.append(e[c])
        b = np.unique(np.clip(np.concatenate(pts), 0, L))
        seg_start = b[:-1]
        mem = {k: contains(s[c], e[c], seg_start) for k, (s, e) in sets.items()}
        lab = np.full(len(seg_start), CLASSES.index("quiet_inter"), np.int8)
        lab[mem["G"]] = CLASSES.index("quiet_genic")
        lab[mem["Uexp"]] = CLASSES.index("flank")
        lab[mem["Ub"]] = CLASSES.index("ub_other")
        lab[mem["A"]] = CLASSES.index("active")
        lab[mem["M"]] = CLASSES.index("me3_only")
        lab[mem["M"] & mem["A"]] = CLASSES.index("bivalent")
        lab[mem["X"]] = EXCLUDED
        part[c] = (b, lab)
    return part


def as_sets(d):
    return ({c: d[c][0] for c in CHROMS}, {c: d[c][1] for c in CHROMS})


def class_bp(part):
    rows = []
    for c in CHROMS:
        b, lab = part[c]
        w = np.diff(b)
        rows.append(np.bincount(lab, weights=w, minlength=EXCLUDED + 1))
    tot = np.sum(rows, axis=0)
    return pd.Series(tot, index=CLASSES + ["excluded"]).astype(np.int64)


def interval_bp_in_readable(part, ivs):
    """bp of merged intervals overlapping readable (non-excluded) bases, by class."""
    tot = np.zeros(EXCLUDED + 1)
    for c in CHROMS:
        b, lab = part[c]
        s, e = ivs[c]
        pts = np.unique(np.concatenate([b, s, e]))
        pts = pts[(pts >= 0) & (pts <= b[-1])]
        st = pts[:-1]
        w = np.diff(pts)
        inside = contains(s, e, st)
        seglab = lab[np.searchsorted(b, st, side="right") - 1]
        tot += np.bincount(seglab[inside], weights=w[inside], minlength=EXCLUDED + 1)
    return pd.Series(tot, index=CLASSES + ["excluded"]).astype(np.int64)


def global_partition(sizes, part):
    offs, bounds, labs, acc = {}, [], [], 0
    for i, c in enumerate(CHROMS, start=1):
        b, lab = part[c]
        offs[i] = acc
        bounds.append(b[:-1] + acc)
        labs.append(lab)
        acc += sizes[c][0]
    return offs, np.concatenate(bounds), np.concatenate(labs), acc


def global_intervals(sizes, ivs, offs):
    s = np.concatenate([ivs[c][0] + offs[i] for i, c in enumerate(CHROMS, start=1)])
    e = np.concatenate([ivs[c][1] + offs[i] for i, c in enumerate(CHROMS, start=1)])
    return s, e


def count_library(srr, offs, gb, glab, ups, downs, sizes):
    t = pq.read_table(os.path.join(FRAG_DIR, f"{srr}.parquet"),
                      columns=["ch", "left", "span", "mapq"])
    ch = t.column("ch").to_numpy()
    left = t.column("left").to_numpy()
    span = t.column("span").to_numpy()
    mapq = t.column("mapq").to_numpy()
    n_raw = len(ch)
    if ch.min() < 1 or ch.max() > 19:
        sys.exit(f"{srr}: unexpected ch values {ch.min()}..{ch.max()}")
    q = mapq >= 30
    n_q = int(q.sum())
    key = ((ch[q].astype(np.uint64) << np.uint64(48))
           | (left[q].astype(np.uint64) << np.uint64(16))
           | span[q].astype(np.uint64))
    key = np.unique(key)
    n_dedup = len(key)
    kch = (key >> np.uint64(48)).astype(np.int64)
    kleft = ((key >> np.uint64(16)) & np.uint64(0xFFFFFFFF)).astype(np.int64)
    kspan = (key & np.uint64(0xFFFF)).astype(np.int64)
    mid = kleft + kspan // 2
    lengths = np.array([sizes[c][0] for c in CHROMS])
    if (mid >= lengths[kch - 1]).any():
        sys.exit(f"{srr}: midpoint beyond chromosome end")
    off_arr = np.array([offs[i] for i in range(1, 20)], np.int64)
    gpos = mid + off_arr[kch - 1]
    lab = glab[np.searchsorted(gb, gpos, side="right") - 1]
    counts = np.bincount(lab, minlength=EXCLUDED + 1)
    readable = lab != EXCLUDED
    n_up = int((contains(*ups, gpos) & readable).sum())
    n_down = int((contains(*downs, gpos) & readable).sum())
    up_any = int(contains(*ups, gpos).sum())
    down_any = int(contains(*downs, gpos).sum())
    return dict(n_raw=n_raw, n_mapq30=n_q, n_dedup=n_dedup,
                n_excluded=int(counts[EXCLUDED]), n_denominator=int(readable.sum()),
                n_ub_up=n_up, n_ub_down=n_down, n_ub_up_any=up_any,
                n_ub_down_any=down_any,
                **{f"n_{k}": int(counts[i]) for i, k in enumerate(CLASSES)})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--scratch", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    os.makedirs(args.scratch, exist_ok=True)

    sizes = chrom_sizes()
    log("reading peak and annotation BEDs")
    beds = {k: bed_by_chrom(read_bed(os.path.join(EPI, f"{k}_ctrl.bed")))
            for k in ["K27me3", "K27ac", "K4me3", "ATAC", "K119ub"]}
    genes = bed_by_chrom(read_bed(GENES, chrom_col_prefix="chr", header=True))
    gaps = bed_by_chrom(read_bed(GAPS))
    ups = bed_by_chrom(read_bed(UB_UP))
    downs = bed_by_chrom(read_bed(UB_DOWN))

    log("scanning reference for N runs")
    nr, ncounts = n_runs(sizes)
    n_lower = sum(v[1] for v in ncounts.values())
    log(f"autosomal N bases {sum(v[0] for v in ncounts.values()):,}; lowercase n {n_lower:,}")

    def union(*ds):
        return {c: merge(np.concatenate([d[c][0] for d in ds]),
                         np.concatenate([d[c][1] for d in ds])) for c in CHROMS}

    A = union(beds["K27ac"], beds["K4me3"], beds["ATAC"])
    M = beds["K27me3"]
    Ub = beds["K119ub"]
    U = union(A, M, Ub)
    Uexp = {c: merge(np.clip(U[c][0] - FLANK, 0, None),
                     np.minimum(U[c][1] + FLANK, sizes[c][0])) for c in CHROMS}
    X = union(gaps, nr)
    sets = {"A": as_sets(A), "M": as_sets(M), "Ub": as_sets(Ub),
            "Uexp": as_sets(Uexp), "G": as_sets(genes), "X": as_sets(X)}

    log("building partition")
    part = build_partition(sizes, sets)
    bp = class_bp(part)
    total_len = sum(sizes[c][0] for c in CHROMS)
    if int(bp.sum()) != total_len:
        sys.exit(f"partition bp {bp.sum()} != genome {total_len}")
    # Independent geometric checks by direct interval subtraction lengths
    def ivlen(d):
        return int(sum((d[c][1] - d[c][0]).sum() for c in CHROMS))
    log(f"partition sums to {total_len:,} bp; excluded {bp['excluded']:,}")
    up_bp = interval_bp_in_readable(part, ups)
    down_bp = interval_bp_in_readable(part, downs)
    geo = pd.DataFrame({"bp_readable_class": bp, "ub_up_bp": up_bp,
                        "ub_down_bp": down_bp})
    geo.index.name = "class"
    geo["fraction_of_readable"] = geo["bp_readable_class"] / bp[CLASSES].sum()
    geo.loc["excluded", "fraction_of_readable"] = np.nan
    geo.to_csv(os.path.join(args.out, "class_bp.tsv"), sep="\t")
    raw = pd.Series({"A_union": ivlen(A), "M": ivlen(M), "Ub": ivlen(Ub),
                     "U": ivlen(U), "Uexp": ivlen(Uexp), "genes": ivlen(genes),
                     "gaps": ivlen(gaps), "Nruns_ge50": ivlen(nr), "X": ivlen(X),
                     "ub_up": ivlen(ups), "ub_down": ivlen(downs),
                     "autosomal_N_bases": sum(v[0] for v in ncounts.values()),
                     "autosome_length": total_len})
    raw.to_csv(os.path.join(args.out, "set_bp.tsv"), sep="\t", header=["bp"])
    log("class bp:\n" + geo.to_string())

    offs, gb, glab, _ = global_partition(sizes, part)
    gups = global_intervals(sizes, ups, offs)
    gdowns = global_intervals(sizes, downs, offs)

    rows = []
    for sample, srr, geno, date in LIBRARIES:
        log(f"counting {sample} {srr}")
        r = count_library(srr, offs, gb, glab, gups, gdowns, sizes)
        rows.append(dict(sample=sample, srr=srr, genotype=geno, date=date, **r))
    lib = pd.DataFrame(rows)
    if not (lib[[f"n_{k}" for k in CLASSES]].sum(axis=1) == lib["n_denominator"]).all():
        sys.exit("class counts do not sum to denominator")
    for k in CLASSES + ["ub_up", "ub_down"]:
        lib[f"share_{k}"] = lib[f"n_{k}"] / lib["n_denominator"]
    lib.to_csv(os.path.join(args.out, "library_shares.tsv"), sep="\t", index=False)

    # Per date: mean log2(share) mutants minus mean log2(share) controls
    eff = []
    for k in CLASSES + ["ub_up", "ub_down"]:
        lib["l2"] = np.log2(lib[f"share_{k}"])
        per = lib.groupby(["date", "genotype"])["l2"].mean().unstack("genotype")
        d = (per["mut"] - per["ctrl"])
        rec = {"class": k, **{f"date_{dt}": v for dt, v in d.items()},
               "mean_over_dates": d.mean(), "sd_over_dates": d.std(ddof=1),
               "n_dates_positive": int((d > 0).sum()),
               "ctrl_mean_share": lib.loc[lib.genotype == "ctrl", f"share_{k}"].mean(),
               "mut_mean_share": lib.loc[lib.genotype == "mut", f"share_{k}"].mean()}
        eff.append(rec)
    lib = lib.drop(columns="l2")
    eff = pd.DataFrame(eff)
    eff.to_csv(os.path.join(args.out, "date_effects.tsv"), sep="\t", index=False)
    log("date effects:\n" + eff.to_string())

    # Contrasts of interest: me3_only relative to quiet and active
    contr = []
    for a, b in [("me3_only", "quiet_genic"), ("me3_only", "quiet_inter"),
                 ("me3_only", "active"), ("bivalent", "active"),
                 ("ub_other", "active")]:
        da = eff.set_index("class").loc[a]
        db = eff.set_index("class").loc[b]
        dates = [c for c in eff.columns if c.startswith("date_")]
        dd = da[dates].astype(float) - db[dates].astype(float)
        contr.append({"contrast": f"{a} - {b}", **dd.to_dict(),
                      "mean_over_dates": dd.mean()})
    pd.DataFrame(contr).to_csv(os.path.join(args.out, "contrasts.tsv"), sep="\t",
                               index=False)
    log("done")


if __name__ == "__main__":
    main()
