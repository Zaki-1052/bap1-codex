# research/reviews/opus_audit/chromhmm/code/state_overlap.py
"""Mark composition of the four 251230 ChromHMM state BEDs used in the BAP1 manuscript.

Purpose (audit unit "chromhmm"): the model files behind the state BEDs are not on EC2,
so we estimate each state's mark composition from peak calls, in ChromHMM's own unit
(200 bp bins aligned to multiples of 200). For each state and each peak set we report

  p_state   fraction of the state's 200 bp bins overlapped (>=1 bp) by the peak set
            (the same presence rule as ChromHMM BinarizeBed -peaks; an emission-like proxy)
  p_genome  the same fraction over all bins of chr1-19 and chrX
  fold      p_state / p_genome
  share_of_peakbins   fraction of the peak set's bins that fall in the state
  peaks_hit / n_peaks peaks (intervals) overlapping >= 1 state bin

Peak sets come from three independent sources (see README): Parmar et al. 2025 wild-type
C57BL/6J cerebellum (P12 "Early", P94 "Late"), Bap1 adult control and mutant consensus
peaks, Bap1 P12 control and mutant consensus peaks, and the adult/P12 DiffBind full-peak
classes. Derived subsets test which age and genotype the states follow:
  *_only = peaks of A with no overlap (>=1 bp) with any peak of B.

Inputs are read-only lab files; outputs go to ../results/. Fails loudly on missing input.
"""
import argparse
import gzip
import os
import sys
import time

import numpy as np
import pandas as pd

BIN = 200
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX"]

STATE_DIR = "/data/rs_256/genomewide_plots"
STATES = {
    "S2_facultative_heterochromatin": "251230-Challana-EmissionState2-facultativeheterochromatin.bed",
    "S3_bivalent": "251230-Challana-EmissionState3-bivalent.bed",
    "S12_active_enhancer": "251230-Challana-EmissionState12-activeenhancer.bed",
    "S14_active_promoter(file_says_12)": "251230-Challana-EmissionState12-activepromoter.bed",
}

EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
P12 = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/P12"
WT = "/data2/rs_256/hic/cool/mariner_hi-c/peaks"
FULL = "/data2/codex/research/paper/fullpeaks"   # zero-based BED4 conversions (Astra), read-only

PEAKSETS = {
    # Parmar et al. 2025 wild-type C57BL/6J, P94 ("Late") and P12 ("Early"); one replicate file each
    "WT_P94_H3K27ac(Late2)": f"{WT}/beds/H3K27acCerebellumLate2.bed",
    "WT_P94_H3K27me3(Late1)": f"{WT}/beds/H3K27me3CerebellumLate1.bed",
    "WT_P94_H3K4me1(Late1)": f"{WT}/beds/H3K4me1CerebellumLate1.bed",
    "WT_P94_H3K4me3(Late2)": f"{WT}/beds/H3K4me3CerebellumLate2.bed",
    "WT_P94_H3K9ac(Late1)": f"{WT}/h3k9/H3K9acCerebellumLate1.bed",
    "WT_P94_H3K9ac(Late2)": f"{WT}/h3k9/H3K9acCerebellumLate2.bed",
    "WT_P12_H3K27ac(Early2)": f"{WT}/beds/H3K27acCerebellumEarly2.bed",
    "WT_P12_H3K27me3(Early1)": f"{WT}/beds/H3K27me3CerebellumEarly1.bed",
    "WT_P12_H3K4me1(Early1)": f"{WT}/beds/H3K4me1CerebellumEarly1.bed",
    "WT_P12_H3K4me3(Early2)": f"{WT}/beds/H3K4me3CerebellumEarly2.bed",
    "WT_P12_H3K9me3(Early1)": f"{WT}/h3k9/H3K9me3CerebellumEarly1.bed",
    "WT_P12_H3K9me3(Early2)": f"{WT}/h3k9/H3K9me3CerebellumEarly2.bed",
    # Bap1 adult consensus peaks by genotype
    "Bap1ad_ctrl_H2AK119ub": f"{EPI}/K119ub_ctrl.bed",
    "Bap1ad_mut_H2AK119ub": f"{EPI}/K119ub_mut.bed",
    "Bap1ad_ctrl_H3K27ac": f"{EPI}/K27ac_ctrl.bed",
    "Bap1ad_mut_H3K27ac": f"{EPI}/K27ac_mut.bed",
    "Bap1ad_ctrl_H3K27me3": f"{EPI}/K27me3_ctrl.bed",
    "Bap1ad_mut_H3K27me3": f"{EPI}/K27me3_mut.bed",
    "Bap1ad_ctrl_H3K4me3": f"{EPI}/K4me3_ctrl.bed",
    "Bap1ad_mut_H3K4me3": f"{EPI}/K4me3_mut.bed",
    "Bap1ad_ctrl_ATAC": f"{EPI}/ATAC_ctrl.bed",
    "Bap1ad_mut_ATAC": f"{EPI}/ATAC_mut.bed",
    "Bap1ad_ctrl_RING1B": f"{EPI}/adult_ctrl_Ring1B.bed",
    "Bap1ad_mut_RING1B": f"{EPI}/adult_mut_Ring1B.bed",
    # Bap1 P12 consensus peaks by genotype
    "Bap1P12_ctrl_H2AK119ub": f"{P12}/P12_K119ub_ctrl.bed",
    "Bap1P12_mut_H2AK119ub": f"{P12}/P12_K119ub_mut.bed",
    "Bap1P12_ctrl_H3K27ac": f"{P12}/P12_K27ac_ctrl.bed",
    "Bap1P12_mut_H3K27ac": f"{P12}/P12_K27ac_mut.bed",
    "Bap1P12_ctrl_H3K27me3": f"{P12}/P12_K27me3_ctrl.bed",
    "Bap1P12_mut_H3K27me3": f"{P12}/P12_K27me3_mut.bed",
}

# DiffBind full-peak classes (BED4 column 4 = up/down/below_cutoff), adult and P12
FULLPEAK = {
    "DB_adult_H2AK119ub": f"{FULL}/adult_H2AK119ub.bed.gz",
    "DB_adult_H3K27ac": f"{FULL}/adult_H3K27ac.bed.gz",
    "DB_adult_H3K27me3": f"{FULL}/adult_H3K27me3.bed.gz",
    "DB_adult_ATAC": f"{FULL}/adult_ATAC.bed.gz",
    "DB_P12_H2AK119ub": f"{FULL}/P12_H2AK119ub.bed.gz",
    "DB_P12_H3K27ac": f"{FULL}/P12_H3K27ac.bed.gz",
    "DB_P12_H3K27me3": f"{FULL}/P12_H3K27me3.bed.gz",
}

# "A only" subsets: peaks of A without any overlap with B
ONLY = [
    ("WT_P94_H3K27ac(Late2)", "WT_P12_H3K27ac(Early2)", "WT_lateonly_H3K27ac"),
    ("WT_P12_H3K27ac(Early2)", "WT_P94_H3K27ac(Late2)", "WT_earlyonly_H3K27ac"),
    ("WT_P94_H3K27me3(Late1)", "WT_P12_H3K27me3(Early1)", "WT_lateonly_H3K27me3"),
    ("WT_P12_H3K27me3(Early1)", "WT_P94_H3K27me3(Late1)", "WT_earlyonly_H3K27me3"),
    ("WT_P94_H3K4me1(Late1)", "WT_P12_H3K4me1(Early1)", "WT_lateonly_H3K4me1"),
    ("WT_P12_H3K4me1(Early1)", "WT_P94_H3K4me1(Late1)", "WT_earlyonly_H3K4me1"),
    ("WT_P94_H3K4me3(Late2)", "WT_P12_H3K4me3(Early2)", "WT_lateonly_H3K4me3"),
    ("WT_P12_H3K4me3(Early2)", "WT_P94_H3K4me3(Late2)", "WT_earlyonly_H3K4me3"),
    ("Bap1ad_ctrl_H2AK119ub", "Bap1ad_mut_H2AK119ub", "Bap1ad_ctrlonly_H2AK119ub"),
    ("Bap1ad_mut_H2AK119ub", "Bap1ad_ctrl_H2AK119ub", "Bap1ad_mutonly_H2AK119ub"),
    ("Bap1ad_ctrl_H3K27ac", "Bap1ad_mut_H3K27ac", "Bap1ad_ctrlonly_H3K27ac"),
    ("Bap1ad_mut_H3K27ac", "Bap1ad_ctrl_H3K27ac", "Bap1ad_mutonly_H3K27ac"),
    ("Bap1ad_ctrl_H3K27me3", "Bap1ad_mut_H3K27me3", "Bap1ad_ctrlonly_H3K27me3"),
    ("Bap1ad_mut_H3K27me3", "Bap1ad_ctrl_H3K27me3", "Bap1ad_mutonly_H3K27me3"),
    ("Bap1ad_ctrl_H3K4me3", "Bap1ad_mut_H3K4me3", "Bap1ad_ctrlonly_H3K4me3"),
    ("Bap1ad_mut_H3K4me3", "Bap1ad_ctrl_H3K4me3", "Bap1ad_mutonly_H3K4me3"),
    ("Bap1ad_ctrl_ATAC", "Bap1ad_mut_ATAC", "Bap1ad_ctrlonly_ATAC"),
    ("Bap1ad_mut_ATAC", "Bap1ad_ctrl_ATAC", "Bap1ad_mutonly_ATAC"),
    ("Bap1ad_ctrl_H2AK119ub", "Bap1P12_ctrl_H2AK119ub", "Bap1ctrl_adultonly_H2AK119ub"),
    ("Bap1P12_ctrl_H2AK119ub", "Bap1ad_ctrl_H2AK119ub", "Bap1ctrl_P12only_H2AK119ub"),
    ("Bap1ad_ctrl_H3K27ac", "Bap1P12_ctrl_H3K27ac", "Bap1ctrl_adultonly_H3K27ac"),
    ("Bap1P12_ctrl_H3K27ac", "Bap1ad_ctrl_H3K27ac", "Bap1ctrl_P12only_H3K27ac"),
    ("Bap1ad_ctrl_H3K27me3", "Bap1P12_ctrl_H3K27me3", "Bap1ctrl_adultonly_H3K27me3"),
    ("Bap1P12_ctrl_H3K27me3", "Bap1ad_ctrl_H3K27me3", "Bap1ctrl_P12only_H3K27me3"),
]


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def read_bed(path, keep_name=False):
    if not os.path.exists(path):
        sys.exit(f"MISSING INPUT: {path}")
    opener = gzip.open if path.endswith(".gz") else open
    rows = []
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "#", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(float(f[1])), int(float(f[2])), f[3] if (keep_name and len(f) > 3) else ""))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "name"])
    if (df["end"] <= df["start"]).any():
        sys.exit(f"NON-POSITIVE INTERVAL in {path}")
    return df


def chrom_sizes(path):
    cs = pd.read_csv(path, sep="\t", header=None, names=["chrom", "size"])
    cs = cs[cs.chrom.isin(CHROMS)].set_index("chrom")["size"].to_dict()
    missing = [c for c in CHROMS if c not in cs]
    if missing:
        sys.exit(f"chrom sizes missing {missing}")
    return cs


def bin_mask(df, sizes):
    """Boolean per-chrom arrays: bin overlapped by >= 1 bp of any interval."""
    out = {}
    for c in CHROMS:
        n = sizes[c] // BIN + 1
        diff = np.zeros(n + 1, dtype=np.int32)
        sub = df[df.chrom == c]
        if len(sub):
            s = (sub.start.values // BIN).clip(0, n - 1)
            e = ((sub.end.values - 1) // BIN).clip(0, n - 1) + 1
            np.add.at(diff, s, 1)
            np.add.at(diff, e, -1)
        out[c] = np.cumsum(diff[:-1]) > 0
    return out


def interval_hits(df, mask):
    """Number of intervals in df overlapping >= 1 True bin of mask."""
    hits = 0
    for c in CHROMS:
        sub = df[df.chrom == c]
        if not len(sub):
            continue
        m = mask[c]
        cs = np.concatenate([[0], np.cumsum(m)])
        s = (sub.start.values // BIN).clip(0, len(m) - 1)
        e = ((sub.end.values - 1) // BIN).clip(0, len(m) - 1) + 1
        hits += int(((cs[e] - cs[s]) > 0).sum())
    return hits


def only(a, b):
    """Intervals of a without any >= 1 bp overlap with b (exact, not binned)."""
    keep = []
    for c in sorted(set(a.chrom)):
        aa = a[a.chrom == c].sort_values("start")
        bb = b[b.chrom == c].sort_values("start")
        if not len(bb):
            keep.append(aa)
            continue
        # merge b, then for each a find any overlap
        bs, be = bb.start.values, bb.end.values
        order = np.argsort(bs)
        bs, be = bs[order], be[order]
        mbs, mbe = [bs[0]], [be[0]]
        for s, e in zip(bs[1:], be[1:]):
            if s <= mbe[-1]:
                mbe[-1] = max(mbe[-1], e)
            else:
                mbs.append(s)
                mbe.append(e)
        mbs, mbe = np.array(mbs), np.array(mbe)
        i = np.searchsorted(mbs, aa.end.values, side="left") - 1  # last merged b starting before a.end
        ov = (i >= 0) & (mbe[np.clip(i, 0, None)] > aa.start.values)
        keep.append(aa[~ov])
    return pd.concat(keep, ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chromsizes", default="/data2/rs_256/hic/cool/mariner_hi-c/peaks/mm10.chrom.sizes")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    sizes = chrom_sizes(args.chromsizes)
    genome_bins = sum(sizes[c] // BIN + 1 for c in CHROMS)
    log(f"genome bins chr1-19,X: {genome_bins}")

    state_masks, state_info = {}, []
    for sname, fn in STATES.items():
        df = read_bed(os.path.join(STATE_DIR, fn), keep_name=True)
        labels = sorted(set(df.name))
        n_all = len(df)
        df = df[df.chrom.isin(CHROMS)]
        if ((df.start % BIN) != 0).any() or ((df.end % BIN) != 0).any():
            sys.exit(f"state BED {fn} not on 200 bp grid")
        state_masks[sname] = bin_mask(df, sizes)
        nb = sum(state_masks[sname][c].sum() for c in CHROMS)
        state_info.append(dict(state=sname, file=fn, label_in_file=",".join(labels), segments_all=n_all,
                               segments_chr1_19X=len(df), bins=int(nb), bp=int(nb * BIN),
                               genome_fraction=nb / genome_bins))
        log(f"{sname}: label {labels} segments {len(df)} bins {nb}")
    pd.DataFrame(state_info).to_csv(os.path.join(args.out, "state_summary.tsv"), sep="\t", index=False)

    # pairwise overlap between states (should be zero: one state per bin)
    pair = []
    names = list(state_masks)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ov = sum((state_masks[a][c] & state_masks[b][c]).sum() for c in CHROMS)
            pair.append(dict(a=a, b=b, shared_bins=int(ov)))
    pd.DataFrame(pair).to_csv(os.path.join(args.out, "state_pairwise_overlap.tsv"), sep="\t", index=False)

    peaks = {k: read_bed(v) for k, v in PEAKSETS.items()}
    for k, v in FULLPEAK.items():
        df = read_bed(v, keep_name=True)
        for cls in ["up", "down", "below_cutoff"]:
            peaks[f"{k}_{cls}"] = df[df.name == cls].reset_index(drop=True)
        peaks[f"{k}_all"] = df.reset_index(drop=True)
    for a, b, name in ONLY:
        peaks[name] = only(peaks[a], peaks[b])

    rows = []
    for pname, pdf in peaks.items():
        pdf = pdf[pdf.chrom.isin(CHROMS)]
        pm = bin_mask(pdf, sizes)
        p_bins = sum(pm[c].sum() for c in CHROMS)
        p_genome = p_bins / genome_bins
        for sname, sm in state_masks.items():
            s_bins = sum(sm[c].sum() for c in CHROMS)
            both = sum((sm[c] & pm[c]).sum() for c in CHROMS)
            rows.append(dict(peakset=pname, state=sname, n_peaks=len(pdf), peak_bins=int(p_bins),
                             state_bins=int(s_bins), both_bins=int(both),
                             p_state=both / s_bins, p_genome=p_genome,
                             fold=(both / s_bins) / p_genome if p_genome > 0 else np.nan,
                             share_of_peakbins=both / p_bins if p_bins else np.nan,
                             peaks_hit=interval_hits(pdf, sm)))
        log(f"done {pname} n={len(pdf)}")
    res = pd.DataFrame(rows)
    res["frac_peaks_hit"] = res.peaks_hit / res.n_peaks
    res.to_csv(os.path.join(args.out, "state_mark_overlap.tsv"), sep="\t", index=False, float_format="%.5g")
    log("wrote state_mark_overlap.tsv")


if __name__ == "__main__":
    main()
