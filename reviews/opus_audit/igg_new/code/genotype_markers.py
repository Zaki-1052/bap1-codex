# research/reviews/opus_audit/igg_new/code/genotype_markers.py
"""Task part 1 (genotype): Math1-Cre and Bap1-deletion markers in the two IgG bigWigs, calibrated on
lab bigWigs of known genotype (adult ATAC and H2AK119ub plotted tracks, 6 control v 6 mutant each).

Markers
  atoh1      chr6:64,725,000-64,735,000 (lab 'Atoh1_locus'), signal per bp vs +-1 Mb flanks (window excluded).
             The Math1-Cre transgene carries Atoh1 enhancer sequence, so Cre carriers have extra DNA there.
             Also the largest 500 bp bin inside the window over the flank density (a sharp pileup).
  insertion  chr8:49,660,000-49,835,000 (lab 'Math1cre_insertion_site') vs +-2 Mb flanks.
  bap1       floxed core chr14:31,254,033-31,256,791 (exon 6 start to exon 12 end, 1-based) vs flanks
             chr14:31,243,400-31,253,400 and 31,257,400-31,267,400 (0-based half-open), each per readable
             (non-N) bp of the lab's hard-masked mm10. Recombined (deleted) Bap1 lowers the core.
Ratios are scale-free within a track, so normalized plotted tracks can serve as calibration.
For the IgG tracks, approximate fragment counts in each window use 300 value*bp per fragment
(each fragment counted on both mates, ~100 bp extension; conservative) and 150 (counted once).
Outputs results/genotype_markers.tsv, results/atoh1_profile_500bp.tsv.
"""
import datetime
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bwsum import IGG, cumulative, window_sum  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"
LAB_FASTA = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
PLOTS = "/data/rs_256/genomewide_plots"
CAL = {**{f"ATAC{g}{i}": f"{PLOTS}/ATAC{g}{i}.bw" for g in ("ctrl", "mut") for i in range(1, 7)},
       **{f"H2AK119ub{g}{i}": f"{PLOTS}/H2AK119ub{g}{i}.bw" for g in ("Ctrl", "Mut") for i in range(1, 7)}}
ATOH1 = ("chr6", 64725000, 64735000, 1_000_000)
INS = ("chr8", 49660000, 49835000, 2_000_000)
CORE = ("chr14", 31254032, 31256791)
FLANKS = [("chr14", 31243400, 31253400), ("chr14", 31257400, 31267400)]


def readable_bp(chrom, s, e):
    fai = pd.read_csv(LAB_FASTA + ".fai", sep="\t", header=None, index_col=0)
    length, offset, lb, lw = (int(v) for v in fai.loc[chrom, [1, 2, 3, 4]])
    with open(LAB_FASTA, "rb") as fh:
        first = offset + (s // lb) * lw + s % lb
        last = offset + ((e - 1) // lb) * lw + (e - 1) % lb
        fh.seek(first)
        raw = fh.read(last - first + 1).replace(b"\n", b"")
    if len(raw) != e - s:
        raise RuntimeError(f"read {len(raw)} bases for {chrom}:{s}-{e}")
    return sum(1 for b in raw if b not in b"Nn")


def markers(path, rb):
    bw = pyBigWig.open(path)
    rec = {}
    c, s, e, pad = ATOH1
    x, y = cumulative(bw, c)
    win = window_sum(x, y, s, e)
    flank = window_sum(x, y, s - pad, s) + window_sum(x, y, e, e + pad)
    fd = flank / (2 * pad)
    rec["atoh1_sum"], rec["atoh1_flank_sum"] = win, flank
    rec["atoh1_density_ratio"] = (win / (e - s)) / fd
    edges = np.arange(s, e + 1, 500, dtype=np.float64)
    b500 = np.diff(np.interp(edges, x, y))
    k = int(np.argmax(b500))
    rec["atoh1_max500_bin"] = int(edges[k])
    rec["atoh1_max500_over_flank"] = (b500[k] / 500) / fd
    c, s, e, pad = INS
    x, y = cumulative(bw, c)
    win = window_sum(x, y, s, e)
    flank = window_sum(x, y, s - pad, s) + window_sum(x, y, e, e + pad)
    rec["insertion_density_ratio"] = (win / (e - s)) / (flank / (2 * pad))
    x, y = cumulative(bw, "chr14")
    core = window_sum(x, y, CORE[1], CORE[2])
    fl = sum(window_sum(x, y, a, b) for _, a, b in FLANKS)
    rec["bap1_core_sum"], rec["bap1_flank_sum"] = core, fl
    rec["bap1_core_flank_density_ratio"] = (core / rb["core"]) / (fl / rb["flank"]) if fl > 0 else np.nan
    return rec


def profile(path, name):
    bw = pyBigWig.open(path)
    c, s, e, pad = ATOH1
    x, y = cumulative(bw, c)
    lo, hi = 64_700_000, 64_760_000
    edges = np.arange(lo, hi + 1, 500, dtype=np.float64)
    b = np.diff(np.interp(edges, x, y)) / 500
    fd = (window_sum(x, y, s - pad, s) + window_sum(x, y, e, e + pad)) / (2 * pad)
    return pd.DataFrame({"track": name, "bin_start": edges[:-1].astype(int), "signal_over_flank": b / fd})


def main():
    print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
    rb = {"core": readable_bp(*CORE), "flank": sum(readable_bp(*f) for f in FLANKS)}
    print("readable bp: core", rb["core"], "of", CORE[2] - CORE[1], "; flanks", rb["flank"], "of 20000")
    rows, prof = [], []
    for name, path in {**IGG, **CAL}.items():
        r = markers(path, rb)
        r["track"] = name
        r["group"] = ("IgG" if name.startswith("IgG") else
                      ("ATAC_ctrl" if "ATACctrl" in name else "ATAC_mut" if "ATACmut" in name else
                       "ub_ctrl" if "Ctrl" in name else "ub_mut"))
        rows.append(r)
        prof.append(profile(path, name))
    D = pd.DataFrame(rows)
    # approximate fragment counts and an exact binomial interval for the IgG core/flank density ratio
    p_rb = rb["core"] / (rb["core"] + rb["flank"])
    for per in (300, 150):
        nc = np.round(D.bap1_core_sum / per).astype(int)
        nf = np.round(D.bap1_flank_sum / per).astype(int)
        D[f"core_frag_approx_{per}"], D[f"flank_frag_approx_{per}"] = nc, nf
        lo, hi, pv = [], [], []
        for a, b in zip(nc, nf):
            if a + b == 0:
                lo.append(np.nan); hi.append(np.nan); pv.append(np.nan); continue
            ci = binomtest(a, a + b).proportion_ci(method="exact")
            # convert the proportion interval into a density-ratio interval
            f = lambda p: (p / (1 - p)) / (p_rb / (1 - p_rb)) if p < 1 else np.inf
            lo.append(f(ci.low)); hi.append(f(ci.high))
            # test against a deletion-level ratio of 0.35 (65% of alleles recombined, intact ratio 1)
            p_del = 0.35 * p_rb / (0.35 * p_rb + (1 - p_rb))
            pv.append(binomtest(a, a + b, p_del, alternative="greater").pvalue)
        D[f"bap1_ratio_lo_{per}"], D[f"bap1_ratio_hi_{per}"], D[f"p_vs_deletion0.35_{per}"] = lo, hi, pv
    D.to_csv(OUT / "genotype_markers.tsv", sep="\t", index=False)
    P = pd.concat(prof)
    P.to_csv(OUT / "atoh1_profile_500bp.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    cols = ["track", "group", "atoh1_density_ratio", "atoh1_max500_over_flank", "atoh1_max500_bin",
            "insertion_density_ratio", "bap1_core_flank_density_ratio"]
    print(D[cols].round(3).to_string(index=False))
    print("\ngroup summaries (min / median / max):")
    print(D.groupby("group")[cols[2:4] + cols[5:]].agg(["min", "median", "max"]).round(3).T.to_string())
    print("\nIgG Bap1 counts and intervals:")
    print(D[D.group == "IgG"][["track", "bap1_core_sum", "bap1_flank_sum", "core_frag_approx_300", "flank_frag_approx_300",
                                "bap1_ratio_lo_300", "bap1_ratio_hi_300", "p_vs_deletion0.35_300",
                                "core_frag_approx_150", "flank_frag_approx_150", "bap1_ratio_lo_150", "bap1_ratio_hi_150",
                                "p_vs_deletion0.35_150"]].round(4).to_string(index=False))
    print("\nAtoh1 500 bp profile over flank density, IgG and group medians, bins with any track > 5:")
    W = P.pivot(index="bin_start", columns="track", values="signal_over_flank")
    grp = D.set_index("track").group
    med = pd.DataFrame({g: W[grp[grp == g].index].median(axis=1) for g in grp.unique() if g != "IgG"})
    show = pd.concat([W[list(IGG)], med], axis=1)
    print(show[(show > 5).any(axis=1)].round(1).to_string())


if __name__ == "__main__":
    main()
