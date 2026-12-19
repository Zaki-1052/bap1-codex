# research/investigations/ub_composition/verify/verify_variants.py
"""One-definition-at-a-time sensitivity: exact interval geometry vs the original 50 bp rules.

Written after the blind run (blind_freeze.txt) and after reading ../code/composition.py.
Variants:
  exact      exact base-level classes, exclusion = gaps U N-runs >= 50 bp (the blind result)
  snap       peak, gene and flank sets snapped outward to the 50 bp grid (= the original's
             any-overlap painting and bin-level 100-bin dilation); exclusion exact
  readable50 exact classes; exclusion = 50 bp bins with <50% non-N bases or touching a gap
  both       snap + readable50 (should emulate the original 50 bp implementation)
Overlays are counted in readable space ('ub_up') and, as in the original, over all fragments
('ub_up_any'). Original overlay painting gives up > down > invariant priority; up/down do
not overlap in these files (checked below).

Usage: python -I verify_variants.py --out <dir>
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import verify_composition as vc  # noqa: E402

BIN = 50


def snap(d, sizes):
    out = {}
    for c in vc.CHROMS:
        s, e = d[c]
        out[c] = vc.merge((s // BIN) * BIN, np.minimum(-(-e // BIN) * BIN, sizes[c][0]))
    return out


def readable50_exclusion(sizes, gaps):
    """Bins with <50% non-N bases (bin tail padded as N, as in the original) or touching a gap."""
    out = {}
    with open(vc.FASTA, "rb") as fh:
        for c in vc.CHROMS:
            length, offset, linebases, linewidth = sizes[c]
            nlines = (length + linebases - 1) // linebases
            fh.seek(offset)
            raw = fh.read(length + nlines * (linewidth - linebases))
            a = np.frombuffer(raw, dtype=np.uint8)
            a = a[(a != 10) & (a != 13)][:length]
            nb = (length + BIN - 1) // BIN
            pad = np.zeros(nb * BIN, bool)
            pad[:length] = ~((a == ord("N")) | (a == ord("n")))
            bad = pad.reshape(nb, BIN).mean(axis=1) < 0.5
            gs, ge = gaps[c]
            for s, e in zip(gs // BIN, (ge - 1) // BIN + 1):
                bad[s:e] = True
            d = np.diff(np.concatenate(([0], bad.view(np.int8), [0])))
            st = np.flatnonzero(d == 1) * BIN
            en = np.minimum(np.flatnonzero(d == -1) * BIN, length)
            out[c] = (st.astype(np.int64), en.astype(np.int64))
    return out


def run_variant(name, sizes, A, M, Ub, genes, X, ups, downs, flank_from_snapped):
    U = {c: vc.merge(np.concatenate([A[c][0], M[c][0], Ub[c][0]]),
                     np.concatenate([A[c][1], M[c][1], Ub[c][1]])) for c in vc.CHROMS}
    Uexp = {c: vc.merge(np.clip(U[c][0] - vc.FLANK, 0, None),
                        np.minimum(U[c][1] + vc.FLANK, sizes[c][0])) for c in vc.CHROMS}
    sets = {"A": vc.as_sets(A), "M": vc.as_sets(M), "Ub": vc.as_sets(Ub),
            "Uexp": vc.as_sets(Uexp), "G": vc.as_sets(genes), "X": vc.as_sets(X)}
    part = vc.build_partition(sizes, sets)
    bp = vc.class_bp(part)
    offs, gb, glab, _ = vc.global_partition(sizes, part)
    gups = vc.global_intervals(sizes, ups, offs)
    gdowns = vc.global_intervals(sizes, downs, offs)
    rows = []
    for sample, srr, geno, date in vc.LIBRARIES:
        r = vc.count_library(srr, offs, gb, glab, gups, gdowns, sizes)
        rows.append(dict(variant=name, sample=sample, srr=srr, genotype=geno, date=date, **r))
        vc.log(f"{name} {sample}")
    return bp, pd.DataFrame(rows)


def shares_and_effects(lib):
    lib = lib.copy()
    for k in vc.CLASSES + ["ub_up", "ub_down", "ub_up_any", "ub_down_any"]:
        lib[f"share_{k}"] = lib[f"n_{k}"] / lib["n_denominator"]
    lib["share_quiet"] = lib.share_quiet_genic + lib.share_quiet_inter
    lib["share_outside_peaks"] = lib.share_quiet + lib.share_flank
    groups = vc.CLASSES + ["quiet", "outside_peaks", "ub_up", "ub_down", "ub_up_any", "ub_down_any"]
    eff = []
    for d, sub in lib.groupby("date"):
        r = {"variant": lib.variant.iloc[0], "date": d}
        for g in groups:
            l2 = np.log2(sub[f"share_{g}"])
            r[g] = l2[sub.genotype == "mut"].mean() - l2[sub.genotype == "ctrl"].mean()
        r["me3_only_minus_quiet"] = r["me3_only"] - r["quiet"]
        r["me3_only_minus_active"] = r["me3_only"] - r["active"]
        eff.append(r)
    return lib, pd.DataFrame(eff)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sizes = vc.chrom_sizes()
    beds = {k: vc.bed_by_chrom(vc.read_bed(os.path.join(vc.EPI, f"{k}_ctrl.bed")))
            for k in ["K27me3", "K27ac", "K4me3", "ATAC", "K119ub"]}
    genes = vc.bed_by_chrom(vc.read_bed(vc.GENES, chrom_col_prefix="chr", header=True))
    gaps = vc.bed_by_chrom(vc.read_bed(vc.GAPS))
    ups = vc.bed_by_chrom(vc.read_bed(vc.UB_UP))
    downs = vc.bed_by_chrom(vc.read_bed(vc.UB_DOWN))
    # up/down overlap check (original paints up over down)
    ov = 0
    for c in vc.CHROMS:
        s, e = downs[c]
        for us, ue in zip(*ups[c]):
            i = np.searchsorted(e, us, side="right")
            while i < len(s) and s[i] < ue:
                ov += min(ue, e[i]) - max(us, s[i])
                i += 1
    vc.log(f"up/down overlapping bp: {ov}")

    def union(*ds):
        return {c: vc.merge(np.concatenate([d[c][0] for d in ds]),
                            np.concatenate([d[c][1] for d in ds])) for c in vc.CHROMS}

    A = union(beds["K27ac"], beds["K4me3"], beds["ATAC"])
    nr, _ = vc.n_runs(sizes)
    X_exact = union(gaps, nr)
    X_bin = readable50_exclusion(sizes, gaps)
    snapA = union(snap(beds["K27ac"], sizes), snap(beds["K4me3"], sizes), snap(beds["ATAC"], sizes))
    variants = {
        "exact": (A, beds["K27me3"], beds["K119ub"], genes, X_exact, ups, downs),
        "snap": (snapA, snap(beds["K27me3"], sizes), snap(beds["K119ub"], sizes),
                 snap(genes, sizes), X_exact, snap(ups, sizes), snap(downs, sizes)),
        "readable50": (A, beds["K27me3"], beds["K119ub"], genes, X_bin, ups, downs),
        "both": (snapA, snap(beds["K27me3"], sizes), snap(beds["K119ub"], sizes),
                 snap(genes, sizes), X_bin, snap(ups, sizes), snap(downs, sizes)),
    }
    bps, libs, effs = {}, [], []
    for name, args in variants.items():
        bp, lib = run_variant(name, sizes, *args, flank_from_snapped=(name in ("snap", "both")))
        bps[name] = bp
        lib, eff = shares_and_effects(lib)
        libs.append(lib)
        effs.append(eff)
    pd.DataFrame(bps).to_csv(os.path.join(a.out, "variant_class_bp.tsv"), sep="\t")
    pd.concat(libs).to_csv(os.path.join(a.out, "variant_library_shares.tsv"), sep="\t", index=False)
    pd.concat(effs).to_csv(os.path.join(a.out, "variant_date_effects.tsv"), sep="\t", index=False)
    vc.log("done")


if __name__ == "__main__":
    main()
