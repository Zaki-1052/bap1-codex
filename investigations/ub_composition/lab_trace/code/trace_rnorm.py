# research/investigations/ub_composition/lab_trace/code/trace_rnorm.py
"""What the lab's percentile ("rnorm") scaling does to the adult H2AK119ub class composition.

Inputs (all read-only):
  rnorm   the 12 plotted adult H2AK119ub tracks, /data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1-6}.bw
          (byte-identical to /media/rs_256/normalization/*_rnorm.bw; checked by md5 in the README)
  input   the 12 tracks named in backup_backupnormalization.r, /media/rs_256/normalization/H2AK119ub{Ctrl,Mut}{1-6}.bw
  extra   alternative 250514 versions (Dec "badagreementwithpriordata" and Mar "-ab") for sensitivity
  frag    50 bp fragment coverage from the reprocessed public fragment files (frag_coverage.py), all and q30u
  labels  control-defined 50 bp classes from composition.py (labels_50bp.npz)
  mask    the lab mask manual.mask.ultimate.bed (158 regions), used exactly as in the lab script

The lab script (media_normalization/backup_backupnormalization.r) does, per library:
  bins = 50 bp bins on chr1-19 + chrX; drop bins that are 0 in every sample; drop masked bins
  z = quantile(x, .99)  (R type 7 = numpy linear); nf = z / z[first sample]; output = round(x / nf, 2)
This script repeats that on each track type, tabulates where the bins at or above each library's
99th percentile fall, and sums every track over the control-defined classes and region sets.

Outputs (--out): quantiles.tsv, threshold_location.tsv, class_sums.tsv, region_sums_<set>.tsv.gz,
chr19_mapping.tsv.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

BIN = 50
AUTOS = [f"chr{i}" for i in range(1, 20)]
CHROMS = AUTOS + ["chrX"]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable", "chrX"]
OVL = ["none", "ub_up", "ub_down", "ub_invariant"]
LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
RNORM = "/data/rs_256/genomewide_plots/H2AK119ub{}.bw"
INPUT = "/media/rs_256/normalization/H2AK119ub{}.bw"
EXTRA = {
    "Ctrl5_dec": "/data/rs_256/genomewide_plots/H2AK119ubCtrl5-badagreementwithpriordata.bw",
    "Ctrl6_dec": "/data/rs_256/genomewide_plots/H2AK119ubCtrl6-badagreementwithpriordata.bw",
    "Mut5_dec": "/data/rs_256/genomewide_plots/H2AK119ubMut5-badagreementwithpriordata.bw",
    "Mut6_dec": "/data/rs_256/genomewide_plots/H2AK119ubMut6-badagreementwithpriordata.bw",
}
MASK = "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
COUNTS = "/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv"
REGIONS = {
    "me3late": "/data2/rs_256/workdir/DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed",
    "me3ctrl": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_ctrl.bed",
    "pcgenes": "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed",
}


def bw_bins(bw, chrom, nb):
    """50 bp bin values of one chromosome; bins absent from the file are 0 (as in a dense lab track)."""
    out = np.zeros(nb, dtype=np.float32)
    iv = bw.intervals(chrom)
    if not iv:
        return out
    a = np.asarray(iv, dtype=np.float64)
    s = a[:, 0].astype(np.int64)
    e = a[:, 1].astype(np.int64)
    if np.any(s % BIN):
        raise ValueError(f"{chrom}: interval start not on a 50 bp boundary")
    b0 = s // BIN
    b1 = np.minimum((e - 1) // BIN + 1, nb)
    rep = b1 - b0
    idx = np.repeat(b0, rep) + (np.arange(rep.sum()) - np.repeat(np.cumsum(rep) - rep, rep))
    out[idx] = np.repeat(a[:, 2], rep).astype(np.float32)
    return out


def mask_bins(mask, chrom, nb):
    """Lab convention: V2 %/% 50 + 1 .. V3 %/% 50 + 1 in 1-based bin units, inclusive."""
    m = np.zeros(nb, dtype=bool)
    for _, r in mask[mask.chrom == chrom].iterrows():
        m[r.start // BIN: min(r.end // BIN + 1, nb)] = True
    return m


def region_pairs(df, chrom, nb):
    """(bin index, region row) pairs for all 50 bp bins overlapped by each region on chrom."""
    d = df[df.chrom == chrom]
    if d.empty:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    b0 = d.start.to_numpy(np.int64) // BIN
    b1 = np.minimum((d.end.to_numpy(np.int64) - 1) // BIN + 1, nb)
    rep = b1 - b0
    bins = np.repeat(b0, rep) + (np.arange(rep.sum()) - np.repeat(np.cumsum(rep) - rep, rep))
    rows = np.repeat(d.index.to_numpy(np.int64), rep)
    return bins, rows


def read_regions(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype={0: str})
    df = df[df.chrom.isin(AUTOS)].reset_index(drop=True)
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cov", default="/data2/codex/work/scratch/opus/lab_trace/cov")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    counts = pd.read_csv(COUNTS, sep="\t")
    srr = {r.public_name.replace("H2AK119ubLate", ""): r.srr for r in counts.itertuples()}
    z = np.load(LABELS)
    mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    regions = {k: read_regions(v) for k, v in REGIONS.items()}

    rn = {l: pyBigWig.open(RNORM.format(l)) for l in LIBS}
    inp = {l: pyBigWig.open(INPUT.format(l)) for l in LIBS}
    ex = {k: pyBigWig.open(v) for k, v in EXTRA.items()}
    cov = {}
    for v in ["all", "q30u"]:
        for l in LIBS:
            cov[(v, l)] = np.load(Path(a.cov) / f"{srr[l]}_{v}.npz")
    nfrag = {k: int(f["n_fragments"]) for k, f in cov.items()}

    types = ["rnorm", "input", "frag_all", "frag_q30u"]
    kept_vals = {t: [] for t in types}
    kept_cls = {t: [] for t in types}
    kept_ovl = {t: [] for t in types}
    class_sum = {}   # (type, lib) -> array over CLASSES
    ovl_sum = {}
    reg_sum = {(k, t): np.zeros((len(df), len(LIBS))) for k, df in regions.items() for t in types}
    chr19 = None

    for chrom in CHROMS:
        length = rn[LIBS[0]].chroms(chrom)
        nb = (length + BIN - 1) // BIN
        if chrom in AUTOS:
            lab = z[f"lab_{chrom}"]
            ovl = z[f"ovl_{chrom}"]
            if lab.size != nb:
                raise ValueError(f"{chrom}: label bins {lab.size} vs bigwig bins {nb}")
        else:
            lab = np.full(nb, CLASSES.index("chrX"), dtype=np.uint8)
            ovl = np.zeros(nb, dtype=np.uint8)
        mats = {
            "rnorm": np.column_stack([bw_bins(rn[l], chrom, nb) for l in LIBS]),
            "input": np.column_stack([bw_bins(inp[l], chrom, nb) for l in LIBS]),
        }
        exm = np.column_stack([bw_bins(ex[k], chrom, nb) for k in EXTRA])
        if chrom in AUTOS:
            for v in ["all", "q30u"]:
                mats[f"frag_{v}"] = np.column_stack([cov[(v, l)][chrom].astype(np.float32) for l in LIBS])
        mb = mask_bins(mask, chrom, nb)
        for t, m in mats.items():
            keep = (m.sum(axis=1) > 0) & ~mb
            kept_vals[t].append(m[keep])
            kept_cls[t].append(lab[keep])
            kept_ovl[t].append(ovl[keep])
            for j, l in enumerate(LIBS):
                class_sum[(t, l)] = class_sum.get((t, l), 0) + np.bincount(lab, weights=m[:, j], minlength=len(CLASSES))
                ovl_sum[(t, l)] = ovl_sum.get((t, l), 0) + np.bincount(ovl, weights=m[:, j], minlength=4)
            if chrom in AUTOS:
                for k, df in regions.items():
                    bins, rows = region_pairs(df, chrom, nb)
                    if bins.size:
                        for j in range(len(LIBS)):
                            reg_sum[(k, t)][:, j] += np.bincount(rows, weights=m[bins, j], minlength=len(df))
        for j, k in enumerate(EXTRA):
            class_sum[("extra", k)] = class_sum.get(("extra", k), 0) + np.bincount(lab, weights=exm[:, j], minlength=len(CLASSES))
            ovl_sum[("extra", k)] = ovl_sum.get(("extra", k), 0) + np.bincount(ovl, weights=exm[:, j], minlength=4)
        if chrom == "chr19":
            r, f = mats["rnorm"], mats["frag_all"]
            chr19 = pd.DataFrame([[np.corrcoef(r[:, i], f[:, k])[0, 1] for k in range(len(LIBS))] for i in range(len(LIBS))],
                                 index=[f"track_{l}" for l in LIBS], columns=[f"frag_{l}" for l in LIBS])
        print(chrom, nb, {t: int(kept_vals[t][-1].shape[0]) for t in mats}, file=sys.stderr, flush=True)

    # quantiles exactly as the lab script (linear interpolation = R type 7), with and without chrX
    qrows, lrows = [], []
    for t in types:
        vals = np.concatenate(kept_vals[t])
        cls = np.concatenate(kept_cls[t])
        ov = np.concatenate(kept_ovl[t])
        auto = cls != CLASSES.index("chrX")
        for j, l in enumerate(LIBS):
            x = vals[:, j].astype(np.float64)
            q = np.quantile(x, [0.985, 0.99, 0.995])
            qa = np.quantile(x[auto], 0.99)
            qrows.append({"type": t, "lib": l, "n_bins_kept": x.size, "n_bins_kept_autosomal": int(auto.sum()),
                          "z99": q[1], "z99_autosomes": qa, "z985": q[0], "z995": q[2],
                          "frac_kept_zero": float((x == 0).mean())})
            top = x >= q[1]
            band = (x >= q[0]) & (x <= q[2])
            for sel_name, sel in [("top1pct", top), ("band985_995", band)]:
                rec = {"type": t, "lib": l, "selection": sel_name, "n_bins": int(sel.sum())}
                cc = np.bincount(cls[sel], minlength=len(CLASSES))
                rec.update({f"n_{c}": int(cc[i]) for i, c in enumerate(CLASSES)})
                oc = np.bincount(ov[sel], minlength=4)
                rec.update({f"n_{o}": int(oc[i]) for i, o in enumerate(OVL)})
                lrows.append(rec)
    qt = pd.DataFrame(qrows)
    for col in ["z99", "z99_autosomes"]:
        ref = qt[qt.lib == "Ctrl1"].set_index("type")[col]
        qt[f"nf_{col}"] = qt[col] / qt.type.map(ref)
    qt.to_csv(out / "quantiles.tsv", sep="\t", index=False)
    pd.DataFrame(lrows).to_csv(out / "threshold_location.tsv", sep="\t", index=False)

    crow = []
    for (t, l), v in class_sum.items():
        rec = {"type": t, "lib": l, "n_fragments": nfrag.get((t.replace("frag_", ""), l), np.nan)}
        rec.update({c: float(v[i]) for i, c in enumerate(CLASSES)})
        rec.update({o: float(ovl_sum[(t, l)][i]) for i, o in enumerate(OVL)})
        crow.append(rec)
    pd.DataFrame(crow).to_csv(out / "class_sums.tsv", sep="\t", index=False)
    for k, df in regions.items():
        for t in types:
            m = pd.DataFrame(reg_sum[(k, t)], columns=LIBS)
            pd.concat([df, m], axis=1).to_csv(out / f"region_sums_{k}_{t}.tsv.gz", sep="\t", index=False)
    chr19.to_csv(out / "chr19_mapping.tsv", sep="\t")
    print("done", file=sys.stderr)


if __name__ == "__main__":
    main()
