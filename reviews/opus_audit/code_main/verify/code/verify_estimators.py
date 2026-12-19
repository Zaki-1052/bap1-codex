# research/reviews/opus_audit/code_main/verify/code/verify_estimators.py
"""Independent check of CM-F4 / CM-F5 / CM-F3 detail (verifier of unit code_main), original counts only.

F4/F5: panel D (figure_main.py) by control H3K27ac decile of one ac date: per-element mean of
       pseudocounted log2 ratios (reproduce figure_panelD.tsv) versus ratio of sums
       log2(sum_e mean_mut_share / sum_e mean_ctrl_share) per date, mean over dates.
F5:    canonical group (36 splits): adult held-out and P12 effects as mean-of-logs with pseudocount
       0.1 / 0.5 / 2 and as ratio of sums.
F3:    ctrl_dev from selection-date controls only (complements held-out-only in verify_temporal.py).
Usage: python verify_estimators.py OUT_PREFIX
"""
import itertools
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

R = "/data2/codex/research/investigations/temporal_order/results/"
FIG = "/data2/codex/research/investigations/ub_composition/results/figure_panelD.tsv"


def log(*a):
    print(datetime.now(timezone.utc).strftime("%H:%M:%S"), *a, flush=True)


def main(prefix):
    log("start")
    C = pd.read_csv(R + "peak_counts.tsv.gz", sep="\t", index_col=0)
    L = pd.read_csv(R + "libraries.tsv", sep="\t", dtype={"date": str})
    tot = L.set_index("name").readable_total
    share = C / tot  # no pseudocount
    base_ok = None

    def libs(mark, age, dates=None, geno=None):
        s = L[(L.mark == mark) & (L.age == age)]
        if dates is not None:
            s = s[s.date.isin(dates)]
        if geno is not None:
            s = s[s.genotype == geno]
        return s

    def mol(names, pc):
        """mean over dates of per-element log2 ratio with pseudocount pc (counts)."""
        cpm = (C + pc) / tot * 1e6
        s = L[L.name.isin(names)]
        v = []
        for _, g in s.groupby("date"):
            if set(g.genotype) != {"ctrl", "mut"}:
                continue
            v.append(np.log2(cpm[g[g.genotype == "mut"].name].mean(axis=1)) - np.log2(cpm[g[g.genotype == "ctrl"].name].mean(axis=1)))
        return pd.concat(v, axis=1).mean(axis=1)

    def ros(names, mask):
        """mean over dates of log2(sum over masked elements of mean mut share / same for ctrl)."""
        s = L[L.name.isin(names)]
        v = []
        for _, g in s.groupby("date"):
            if set(g.genotype) != {"ctrl", "mut"}:
                continue
            m = share.loc[mask, g[g.genotype == "mut"].name].mean(axis=1).sum()
            c = share.loc[mask, g[g.genotype == "ctrl"].name].mean(axis=1).sum()
            v.append(np.log2(m / c))
        return float(np.mean(v))

    ub_ad, ac_ad = list(libs("ub", "adult").name), list(libs("ac", "adult").name)
    base_ok = (C[ub_ad].sum(axis=1) >= 60) & (C[ac_ad].sum(axis=1) >= 60)
    # ---- panel D
    acL = libs("ac", "adult")
    cpm05 = (C + 0.5) / tot * 1e6
    ub_all = mol(ub_ad, 0.5)
    rows = []
    for dsel in sorted(acL.date.unique()):
        lvl = np.log2(cpm05.loc[base_ok, acL[(acL.date == dsel) & (acL.genotype == "ctrl")].name].mean(axis=1))
        q = pd.qcut(lvl, 10, labels=False)
        held = list(acL[acL.date != dsel].name)
        ac_h = mol(held, 0.5)
        for d in range(10):
            idx = q.index[q == d]
            mk = pd.Series(False, index=C.index)
            mk[idx] = True
            rows.append({"dsel": dsel, "decile": d + 1, "ub_mol": ub_all[idx].mean(), "ac_mol": ac_h[idx].mean(),
                         "ub_ros": ros(ub_ad, mk), "ac_ros": ros(held, mk)})
    P = pd.DataFrame(rows).groupby("decile").mean(numeric_only=True)
    fig = pd.read_csv(FIG, sep="\t", index_col=0)
    P["fig_ub"] = fig.ub.to_numpy()
    P["fig_ac"] = fig.ac.to_numpy()
    P.to_csv(prefix + "_panelD.tsv", sep="\t")
    print(P.round(4).to_string())
    print("max |mol - figure|", float(max((P.ub_mol - P.fig_ub).abs().max(), (P.ac_mol - P.fig_ac).abs().max())))
    # ---- canonical splits
    udates = sorted(libs("ub", "adult").date.unique())
    adates = sorted(acL.date.unique())
    p12 = {pc: (mol(list(libs("ub", "P12").name), pc), mol(list(libs("ac", "P12").name), pc)) for pc in [0.1, 0.5, 2.0]}
    cpm = cpm05
    p12c = {m: np.log2(cpm[libs(m, "P12", geno="ctrl").name].mean(axis=1)) for m in ["ub", "ac"]}
    out = []
    for su in itertools.combinations(udates, 2):
        hu = [d for d in udates if d not in su]
        for sa in list(itertools.combinations(adates, 1)) + list(itertools.combinations(adates, 2)):
            ha = [d for d in adates if d not in sa]
            sub_ = mol(list(libs("ub", "adult", su).name), 0.5)
            sac = mol(list(libs("ac", "adult", sa).name), 0.5)
            for gname, gm in {"canonical": (sub_ >= 0.5) & (sac <= -0.5), "neither": (sub_.abs() < 0.15) & (sac.abs() < 0.15)}.items():
                m = gm & base_ok
                rec = {"group": gname, "n": int(m.sum()),
                       "adult_ub_held_mol": mol(list(libs("ub", "adult", hu).name), 0.5)[m].mean(),
                       "adult_ac_held_mol": mol(list(libs("ac", "adult", ha).name), 0.5)[m].mean(),
                       "adult_ub_held_ros": ros(list(libs("ub", "adult", hu).name), m),
                       "adult_ac_held_ros": ros(list(libs("ac", "adult", ha).name), m),
                       "p12_ub_ros": ros(list(libs("ub", "P12").name), m), "p12_ac_ros": ros(list(libs("ac", "P12").name), m),
                       "dev_ub_sel": (np.log2(cpm[libs("ub", "adult", su, "ctrl").name].mean(axis=1)) - p12c["ub"])[m].mean(),
                       "dev_ac_sel": (np.log2(cpm[libs("ac", "adult", sa, "ctrl").name].mean(axis=1)) - p12c["ac"])[m].mean()}
                for pc, (pu, pa) in p12.items():
                    rec[f"p12_ub_mol_pc{pc}"] = pu[m].mean()
                    rec[f"p12_ac_mol_pc{pc}"] = pa[m].mean()
                out.append(rec)
    S = pd.DataFrame(out)
    S.to_csv(prefix + "_splits.tsv", sep="\t", index=False)
    M = S.groupby("group").mean()
    M.to_csv(prefix + "_summary.tsv", sep="\t")
    print(M.round(4).T.to_string())
    can = M.loc["canonical"]
    print("P12/adult fraction ac: mol", round(can["p12_ac_mol_pc0.5"] / can.adult_ac_held_mol, 3),
          "ros", round(can.p12_ac_ros / can.adult_ac_held_ros, 3),
          "ub: mol", round(can["p12_ub_mol_pc0.5"] / can.adult_ub_held_mol, 3), "ros", round(can.p12_ub_ros / can.adult_ub_held_ros, 3))
    log("end")


if __name__ == "__main__":
    main(sys.argv[1])
