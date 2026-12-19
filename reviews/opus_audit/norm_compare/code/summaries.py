# research/reviews/opus_audit/norm_compare/code/summaries.py
"""Benchmark and assumption checks on the per-library scales from methods.py.

1. ESC benchmark: the ChIP-Rx scale of Conway et al. (a_true = log2(N * rx_factor), rx_factor =
   1e6 * fly(input) / (fly(IP) * mouse(input)), Astra's definition in conway_ev_scales.tsv) gives the
   calibrated genotype offset per submission pair; each method's S is compared with it.
2. Adult consistency: S per collection date, SD across dates, sign agreement.
3. Cross-mark agreement on dates shared by marks (2024-01-03 all three; 2024-07-25 H2AK119ub and
   H3K27me3; 2025-04-01 H3K27ac and H3K27me3).
4. E. coli carry-over (adult H2AK119ub only): a = log2(mouse / E. coli pairs), from the spike expansion.
Usage: python summaries.py
"""
import numpy as np
import pandas as pd

from config import ECOLI, ESC_SCALES, UNIT

RES = UNIT / "results"


def main():
    A = pd.read_csv(RES / "library_scales.tsv", sep="\t", dtype={"unit": str})
    lc = pd.read_csv(RES / "library_counts.tsv", sep="\t", dtype={"unit": str})
    methods = [c for c in A.columns if c.startswith("M")]
    # ---- 1. ESC benchmark
    sc = pd.read_csv(ESC_SCALES, sep="\t").set_index("title")
    esc = A[A.system == "esc"].copy()
    esc["a_true"] = np.log2(esc.N.to_numpy() * sc.loc[esc.name, "rx_factor"].to_numpy())
    rows = []
    for mark, e in esc.groupby("mark"):
        for m in ["a_true"] + methods:
            if e[m].isna().all():
                continue
            d = e.groupby(["unit", "genotype"])[m].mean().unstack()
            S = d["mut"] - d["ctrl"]
            for u, s in S.items():
                rows.append(dict(mark=mark, method=m, unit=u, S=s))
    B = pd.DataFrame(rows)
    T = B[B.method == "a_true"][["mark", "unit", "S"]].rename(columns={"S": "S_true"})
    B = B.merge(T, on=["mark", "unit"])
    B["fraction_recovered"] = B.S / B.S_true
    B.to_csv(RES / "esc_benchmark.tsv", sep="\t", index=False)
    W = B.pivot_table(index="method", columns=["mark", "unit"], values="S")
    W.to_csv(RES / "esc_benchmark_wide.tsv", sep="\t")
    print("ESC benchmark: S per pair (a_true = fly ChIP-Rx)")
    print(W.round(3).to_string())
    # ---- 2/3. adult offsets by date, consistency, cross-mark
    S = pd.read_csv(RES / "genotype_offsets_by_unit.tsv", sep="\t", dtype={"unit": str})
    ad = S[S.system == "adult"]
    # E. coli carry-over as a reference row for H2AK119ub
    ec = pd.read_csv(ECOLI, sep="\t")
    ec = ec[ec.mark == "H2AK119ub"]
    ed = ec.groupby(["collection_date", "genotype"]).log2_mouse_over_ecoli.mean().unstack()
    ecS = (ed["mut"] - ed["ctrl"]).rename("S").reset_index().rename(columns={"collection_date": "unit"})
    ecS["system"], ecS["mark"], ecS["method"] = "adult", "H2AK119ub", "M0_ecoli_carryover"
    ad = pd.concat([ad, ecS[ad.columns]], ignore_index=True)
    ad.to_csv(RES / "adult_offsets_by_date.tsv", sep="\t", index=False)
    wide = ad.pivot_table(index="method", columns=["mark", "unit"], values="S")
    wide.to_csv(RES / "adult_offsets_wide.tsv", sep="\t")
    cons = ad.groupby(["mark", "method"]).S.agg(mean="mean", sd="std", min="min", max="max", n="count",
                                                n_pos=lambda x: int((x > 0).sum())).reset_index()
    cons.to_csv(RES / "adult_offset_consistency.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print("\nAdult S by date")
    print(wide.round(3).to_string())
    shared = {"2024-01-03": ["H2AK119ub", "H3K27ac", "H3K27me3"], "2024-07-25": ["H2AK119ub", "H3K27me3"],
              "2025-04-01": ["H3K27ac", "H3K27me3"]}
    xm = []
    for d, marks in shared.items():
        for m in sorted(ad.method.unique()):
            r = {"date": d, "method": m}
            for mk in marks:
                v = ad[(ad.unit == d) & (ad.mark == mk) & (ad.method == m)].S
                r[mk] = float(v.iloc[0]) if len(v) else np.nan
            xm.append(r)
    X = pd.DataFrame(xm)
    X.to_csv(RES / "cross_mark_shared_dates.tsv", sep="\t", index=False)
    print("\nCross-mark S on shared dates")
    print(X.round(3).to_string(index=False))
    # E. coli versus each method across the four H2AK119ub dates
    ub = ad[(ad.mark == "H2AK119ub")].pivot_table(index="unit", columns="method", values="S")
    corr = ub.corr()["M0_ecoli_carryover"].rename("pearson_r_with_ecoli_across_4_dates")
    diff = (ub.sub(ub["M0_ecoli_carryover"], axis=0)).mean().rename("mean_S_minus_ecoli")
    pd.concat([corr, diff], axis=1).to_csv(RES / "ecoli_vs_methods.tsv", sep="\t")


if __name__ == "__main__":
    main()
