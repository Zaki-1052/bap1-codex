# research/reviews/opus_audit/ring1b_propagation/code/genotype_axis.py
"""Do the two RING1B 'mutant' libraries without a detectable Bap1 deletion (Ring1Bmut1 = 260810 idx2,
Ring1Bmut2 = idx4) nevertheless carry the RING1B response seen in the deleted pairs?

Test 1 (held-out axis). The genotype axis is the within-pair centered log2 fold change of pair p4 (prep 260430,
libraries not used by the lab 3rep call or by any 260810 library). Each 260810 library is scored by the
correlation, over the 17,175 consensus peaks, between its deviation from the 260810 six-library mean
(log CPM, centered within control-concentration deciles) and the p4 axis. Controls should score negative,
Bap1-deficient mutants positive. Repeated with the p3 axis for the four libraries outside pair 3.

Test 2 (pair-vs-pair agreement against a within-label null). Correlations between centered LFCs of the labelled
pairs and p4, compared with correlations of p4 with within-label differences of disjoint 260810 libraries
(ctrl-ctrl, mut1-mut2).

Test 3 (independent loci). Mean centered LFC per pair at RING1B consensus peaks containing an adult H2AK119ub
DiffBind gain summit or loss summit (H2AK119ub libraries come from other animals; ring_dna anchors, panel ring).
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parents[1]
RES = H / "results"
DB = RES / "diffbind"
LAB = Path("/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results_ap.txt")
RD = Path("/data2/codex/research/investigations/ring_dna/results")
LIBS260810 = ["ctrl1", "mut1", "ctrl2", "mut2", "ctrl3", "mut3"]


def load():
    lab = pd.read_csv(LAB, sep="\t")
    lab["source_row"] = np.arange(1, len(lab) + 1)
    lab["key"] = lab.Peak_Chr + " " + lab.Peak_Start.astype(str) + " " + lab.Peak_End.astype(str)
    cnt = pd.read_csv(DB / "counts8_raw_on_3rep_consensus.tsv", sep="\t")
    norm = lambda k: " ".join([k.split()[0]] + [str(int(float(v))) for v in k.split()[1:]])
    cnt["key"] = cnt.key.map(norm)
    t = lab.merge(cnt, on="key", validate="1:1")
    ls = pd.read_csv(DB / "counts8_libsizes.tsv", sep="\t").set_index("ID").Reads.astype(float)
    for c in ls.index:
        t[f"lc_{c}"] = np.log2((t[c] + .5) / ls[c] * 1e6)
    t["dec"] = pd.qcut(t.Conc_ctrl, 10, labels=False)
    t["call"] = np.where(t.FDR < .05, np.where(t.Fold > 0, "gain", "loss"), "other")
    return t


def center(t, v):
    """Remove the median of v among non-differential peaks within each concentration decile."""
    med = t[t.call == "other"].assign(v=v).groupby("dec").v.median()
    return v - t.dec.map(med)


def main():
    import sys
    t = load()
    subset = sys.argv[1] if len(sys.argv) > 1 else "all"
    if subset == "auto_no_chr8":
        # drop chrX/chrY and chr8 (Math1-Cre insertion site and the Cre-linked haplotype block chr8:30-43 Mb)
        auto = [f"chr{i}" for i in range(1, 20) if i != 8]
        t = t[t.Peak_Chr.isin(auto)].reset_index(drop=True)
    print("subset", subset, "peaks", len(t))
    global RES
    RES = RES / subset if subset != "all" else RES
    RES.mkdir(exist_ok=True)
    lfc = lambda m, c: center(t, t[f"lc_{m}"] - t[f"lc_{c}"])
    ax4 = lfc("mut4", "ctrl4")
    ax3 = lfc("mut3", "ctrl3")
    mean6 = t[[f"lc_{c}" for c in LIBS260810]].mean(axis=1)
    rows = []
    for lib in LIBS260810:
        dev = center(t, t[f"lc_{lib}"] - mean6)
        r4 = np.corrcoef(dev, ax4)[0, 1]
        r3 = np.corrcoef(dev, ax3)[0, 1] if lib not in ("ctrl3", "mut3") else np.nan
        # restrict to peaks with adequate counts in all 260810 libraries
        ok = (t[LIBS260810].min(axis=1) >= 20).to_numpy()
        r4ok = np.corrcoef(dev[ok], ax4[ok])[0, 1]
        rows.append({"library": lib, "corr_with_p4_axis": r4, "corr_with_p4_axis_min20": r4ok,
                     "corr_with_p3_axis": r3, "n_min20": int(ok.sum())})
    A = pd.DataFrame(rows)
    # axis from p4 restricted to the 6-library deviation of the 260810 controls vs mutants in 3 x 3
    A.to_csv(RES / "genotype_axis_projection.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 200)
    print("Test 1: correlation of each 260810 library's deviation from the 260810 mean with the held-out genotype axes")
    print(A.round(3).to_string(index=False))

    rows = []
    pairs = {"p1 labelled (mut1-ctrl1)": ("mut1", "ctrl1"), "p2 labelled (mut2-ctrl2)": ("mut2", "ctrl2"),
             "p3 labelled (mut3-ctrl3)": ("mut3", "ctrl3")}
    for a, b in combinations(["ctrl1", "ctrl2", "ctrl3"], 2):
        pairs[f"null ctrl ({b}-{a})"] = (b, a)
    pairs["null mut (mut2-mut1)"] = ("mut2", "mut1")
    pairs["mut3-mut1 (deleted minus undeleted)"] = ("mut3", "mut1")
    pairs["mut3-mut2 (deleted minus undeleted)"] = ("mut3", "mut2")
    pairs["mut1-ctrl2 (cross)"] = ("mut1", "ctrl2")
    pairs["mut2-ctrl1 (cross)"] = ("mut2", "ctrl1")
    for name, (m, c) in pairs.items():
        v = lfc(m, c)
        rows.append({"contrast": name, "corr_with_p4": np.corrcoef(v, ax4)[0, 1],
                     "corr_with_p4_nondiff_peaks": np.corrcoef(v[t.call == "other"], ax4[t.call == "other"])[0, 1]})
    B = pd.DataFrame(rows)
    B.to_csv(RES / "genotype_axis_pair_correlations.tsv", sep="\t", index=False, float_format="%.4f")
    print("\nTest 2: correlation with the p4 (260430) centered LFC across 17,175 peaks")
    print(B.round(3).to_string(index=False))

    # Test 3: RING1B peaks containing an adult H2AK119ub DiffBind gain or loss summit
    a = pd.read_csv(RD / "anchors.tsv.gz", sep="\t", usecols=["panel", "row", "ring_source_row", "ub_direction"])
    a = a[a.panel == "ring"].dropna(subset=["ring_source_row"])
    ubdir = a.groupby("ring_source_row").ub_direction.agg(lambda s: "gain" if (s == "gain").any() else ("loss" if (s == "loss").any() else "other"))
    t["ub_at_ring_summit"] = t.source_row.map(ubdir).fillna("not_enrolled")
    rows = []
    for p, (m, c) in {"p1": ("mut1", "ctrl1"), "p2": ("mut2", "ctrl2"), "p3": ("mut3", "ctrl3"), "p4": ("mut4", "ctrl4"),
                      "null ctrl2-ctrl1": ("ctrl2", "ctrl1"), "null ctrl3-ctrl1": ("ctrl3", "ctrl1"),
                      "null ctrl3-ctrl2": ("ctrl3", "ctrl2"), "null mut2-mut1": ("mut2", "mut1")}.items():
        v = lfc(m, c)
        for grp in ["gain", "loss", "other"]:
            for subset, sel in [("all_peaks", t.ub_at_ring_summit.eq(grp)),
                                ("ring_noncalled", t.ub_at_ring_summit.eq(grp) & t.call.eq("other"))]:
                rows.append({"contrast": p, "ub_summit": grp, "ring_subset": subset, "n": int(sel.sum()),
                             "mean_centered_lfc": v[sel].mean()})
    C = pd.DataFrame(rows)
    C.to_csv(RES / "genotype_axis_ub_sites.tsv", sep="\t", index=False, float_format="%.4f")
    print("\nTest 3: mean centered RING1B LFC at RING1B peaks whose summit lies in an adult H2AK119ub gain/loss")
    print(C.pivot_table(index=["contrast"], columns=["ring_subset", "ub_summit"], values="mean_centered_lfc").round(3).to_string())
    print(C.drop_duplicates(["ub_summit", "ring_subset"])[["ub_summit", "ring_subset", "n"]].to_string(index=False))


if __name__ == "__main__":
    main()
