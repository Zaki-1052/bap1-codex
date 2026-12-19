# research/reviews/opus_audit/ring1b_propagation/verify/code/phenotype_check.py
"""Verifier re-test of the auditor's phenotype argument (RP1) and of the deletion counts, from the verifier's
own BAM recount (count_peaks_bam.py), not the auditor's DiffBind count matrix.

Differences from the auditor's genotype_axis.py, chosen to remove possible circularity:
  * concentration strata come from libraries NOT in the ratio (260810 ratios: p4 libraries; p4 ratio: the six
    260810 libraries), to avoid regression to the mean from conditioning on the ratio's own denominator;
  * centering uses RING1B peaks with no adult H2AK119ub DiffBind change (defined from other animals), not the
    'uncalled' peaks of the lab RING1B call (which was made from p1-p3);
  * the locus set is RING1B peaks that contain the summit centre of an adult H2AK119ub DiffBind gain
    (mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt), not Astra's anchor table;
  * both duplicate-retained and duplicate-collapsed fragment counts.
Also: Bap1 floxed-core retention from the verifier's counts, with and without duplicates.
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats.contingency import odds_ratio

V = Path(__file__).resolve().parents[1]
CNT = Path("/data2/codex/work/scratch/opus_audit/ring1b_propagation_verify/counts")
UB = Path("/data2/codex/repos/mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
LIBS = ["ctrl1", "mut1", "ctrl2", "mut2", "ctrl3", "mut3", "ctrl4", "mut4"]
L810 = LIBS[:6]


def load_counts(kind):
    m = None
    for lib in LIBS:
        x = pd.read_csv(CNT / f"{lib}_peaks.tsv.gz", sep="\t")
        if m is None:
            m = x[["seqnames", "start", "end"]].copy()
        else:
            assert (m.start.values == x.start.values).all()
        m[lib] = x[kind].values
    return m


def ub_sets(peaks):
    u = pd.read_csv(UB, sep="\t")
    u["dir"] = np.where(u.FDR < .05, np.where(u.Fold > 0, "gain", "loss"), "other")
    u["c"] = (u.Summit_Start + u.Summit_End) // 2
    lab = np.full(len(peaks), "none", dtype=object)
    for ch, g in u.groupby("Peak_Chr"):
        sel = np.where(peaks.seqnames.values == ch)[0]
        if len(sel) == 0:
            continue
        s0 = peaks.start.values[sel] - 1
        e0 = peaks.end.values[sel]
        for d in ["other", "loss", "gain"]:  # later directions overwrite: gain > loss > other
            c = np.sort(g.c[g.dir == d].values)
            n = np.searchsorted(c, e0, side="left") - np.searchsorted(c, s0, side="left")
            lab[sel[n > 0]] = d
    return pd.Series(lab, index=peaks.index)


def main():
    core = pd.concat([pd.read_csv(CNT / f"{l}_core.tsv", sep="\t") for l in LIBS]).set_index("library")
    core.to_csv(V / "results/core_counts_verifier.tsv", sep="\t")
    print(core[["core_all", "flank_all", "core_dedup", "flank_dedup", "mapped_reads"]].to_string())
    rows = []
    for tag in ["all", "dedup"]:
        for test, ref in [(["mut1", "mut2"], ["ctrl2", "ctrl3", "ctrl4"]), (["ctrl1"], ["ctrl2", "ctrl3", "ctrl4"]),
                          (["mut1", "mut2"], ["ctrl1", "ctrl2", "ctrl3", "ctrl4"]),
                          (["mut3", "mut4"], ["ctrl1", "ctrl2", "ctrl3", "ctrl4"]),
                          (["mut3", "mut4"], ["ctrl2", "ctrl3", "ctrl4"]),
                          (["mut1"], ["ctrl1"]), (["mut2"], ["ctrl2"]), (["mut3"], ["ctrl3"]), (["mut4"], ["ctrl4"])]:
            a = [int(core.loc[test, f"core_{tag}"].sum()), int(core.loc[test, f"flank_{tag}"].sum())]
            b = [int(core.loc[ref, f"core_{tag}"].sum()), int(core.loc[ref, f"flank_{tag}"].sum())]
            r = odds_ratio([a, b])
            lo, hi = r.confidence_interval(.95)
            rows.append({"counts": tag, "test": "+".join(test), "ref": "+".join(ref), "core": a[0], "flank": a[1],
                         "ref_core": b[0], "ref_flank": b[1], "OR": r.statistic, "lo": lo, "hi": hi})
    R = pd.DataFrame(rows)
    R.to_csv(V / "results/core_retention_verifier.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 220)
    print(R.round(3).to_string(index=False))

    out = []
    proj = []
    for kind in ["frag_all", "frag_dedup"]:
        m = load_counts(kind)
        m["ub"] = ub_sets(m)
        lc = {l: np.log2((m[l] + .5) / m[l].sum() * 1e6) for l in LIBS}
        conc810 = pd.qcut(pd.concat([lc[l] for l in L810], axis=1).mean(axis=1), 10, labels=False)
        conc4 = pd.qcut((lc["ctrl4"] + lc["mut4"]) / 2, 10, labels=False)
        ref_other = m.ub.isin(["other", "none"])

        def centered(v, dec):
            med = v[ref_other].groupby(dec[ref_other]).median()
            return v - dec.map(med)

        contr = {"p1 mut1-ctrl1": ("mut1", "ctrl1"), "p2 mut2-ctrl2": ("mut2", "ctrl2"),
                 "p3 mut3-ctrl3": ("mut3", "ctrl3"), "p4 mut4-ctrl4": ("mut4", "ctrl4")}
        for a, b in combinations(["ctrl1", "ctrl2", "ctrl3"], 2):
            contr[f"null {b}-{a}"] = (b, a)
        contr["null mut2-mut1"] = ("mut2", "mut1")
        contr["mut3-mut1"] = ("mut3", "mut1")
        contr["mut3-mut2"] = ("mut3", "mut2")
        for mm in ["mut1", "mut2"]:
            for cc in ["ctrl1", "ctrl2", "ctrl3"]:
                if (mm, cc) not in [("mut1", "ctrl1"), ("mut2", "ctrl2")]:
                    contr[f"cross {mm}-{cc}"] = (mm, cc)
        for name, (x, y) in contr.items():
            dec = conc810 if name.startswith("p4") else conc4
            v = centered(lc[x] - lc[y], dec)
            row = {"counts": kind, "contrast": name}
            for grp in ["gain", "loss", "other", "none"]:
                sel = m.ub == grp
                row[f"n_{grp}"] = int(sel.sum())
                row[f"mean_{grp}"] = float(v[sel].mean())
            row["gain_minus_other"] = row["mean_gain"] - row["mean_other"]
            out.append(row)
        # projection on held-out p4 axis (centered within 260810-mean deciles)
        ax4 = centered(lc["mut4"] - lc["ctrl4"], conc810)
        mean6 = pd.concat([lc[l] for l in L810], axis=1).mean(axis=1)
        for l in L810:
            dev = centered(lc[l] - mean6, conc4)
            proj.append({"counts": kind, "library": l, "corr_with_p4_axis": np.corrcoef(dev, ax4)[0, 1],
                         "corr_with_p4_axis_ubgain_only": np.corrcoef(dev[m.ub == "gain"], ax4[m.ub == "gain"])[0, 1]})
    O = pd.DataFrame(out)
    O.to_csv(V / "results/phenotype_ub_sites_verifier.tsv", sep="\t", index=False, float_format="%.4f")
    print(O[["counts", "contrast", "n_gain", "mean_gain", "mean_loss", "mean_other", "gain_minus_other"]].round(3).to_string(index=False))
    P = pd.DataFrame(proj)
    P.to_csv(V / "results/projection_p4_axis_verifier.tsv", sep="\t", index=False, float_format="%.4f")
    print(P.round(3).to_string(index=False))
    # write count matrices for the DESeq2 refit
    for kind in ["frag_all", "frag_dedup"]:
        m = load_counts(kind)
        m.to_csv(f"/data2/codex/work/scratch/opus_audit/ring1b_propagation_verify/matrix_{kind}.tsv", sep="\t", index=False)
    pd.DataFrame({"library": LIBS, "mapped_reads": core.loc[LIBS, "mapped_reads"].values}).to_csv(
        "/data2/codex/work/scratch/opus_audit/ring1b_propagation_verify/libsizes.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
