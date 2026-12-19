# research/reviews/opus_audit/upstream/code/pc1_audit.py
"""Audit check (upstream unit, item 5): orientation and composition of Astra's 25 kb PC1 table
(work/retained/contacts/pc1_bins.parquet, built by investigations/contacts/code/development.py from
HOMER getHiCcorrDiff-style tables /data2/rs_256/hic/Homer_ref/{P13,adult}_compartments.txt;
identical copies in /data2/rs_256/hic/cool/paper/reference/homer/).

Checks, per chromosome and per library (ctrl_M1-3, mut_M1-3 at P13 and adult):
  * sign of Spearman rho between PC1 and TSS count per bin (ntss), control H3K27ac consensus bp,
    and control H3K27me3 consensus bp. A-positive orientation predicts rho>0 for TSS and H3K27ac.
  * pairwise library agreement (any negative inter-library correlation = a flipped library/chromosome)
  * P13 vs adult control correlation per chromosome
  * that adult_ctrl / adult_mut / adult_change in the table equal the means of the replicate columns
    and the HOMER 'Difference' column (mut - ctrl)
Output: results/pc1_orientation.tsv, results/pc1_library_agreement.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PC = "/data2/codex/work/retained/contacts/pc1_bins.parquet"
HOMER = {a: Path(f"/data2/rs_256/hic/Homer_ref/{a}_compartments.txt") for a in ["P13", "adult"]}
OUT = Path(__file__).resolve().parents[1] / "results"
LIBS = ["ctrl_M1", "ctrl_M2", "ctrl_M3", "mut_M1", "mut_M2", "mut_M3"]


def main():
    d = pd.read_parquet(PC)
    print("bins", len(d), "chroms", sorted(d.chrom.unique(), key=lambda c: int(c[3:])))
    # internal consistency
    for age in ["P13", "adult"]:
        c = d[[f"{age}_{l}" for l in LIBS[:3]]].mean(axis=1)
        m = d[[f"{age}_{l}" for l in LIBS[3:]]].mean(axis=1)
        print(age, "max|ctrl-mean(reps)|", float((c - d[f"{age}_ctrl"]).abs().max()),
              "max|mut-mean(reps)|", float((m - d[f"{age}_mut"]).abs().max()),
              "max|change-(mut-ctrl)|", float(((m - c) - d[f"{age}_change"]).abs().max()))
        h = pd.read_csv(HOMER[age], sep="\t", usecols=["seqnames", "start", "end", "Difference"], dtype={"seqnames": str})
        h = h.rename(columns={"seqnames": "chrom"})
        j = d[["chrom", "start", f"{age}_change"]].merge(h, on=["chrom", "start"], how="left")
        print(age, "rows matched to HOMER", int(j.Difference.notna().sum()), "of", len(j),
              "max|change - HOMER Difference|", float((j[f"{age}_change"] - j.Difference).abs().max()))
    rows, agree = [], []
    for ch, g in d.groupby("chrom"):
        for age in ["P13", "adult"]:
            for lib in LIBS + ["ctrl", "mut"]:
                x = g[f"{age}_{lib}"]
                r = {"chrom": ch, "age": age, "lib": lib, "n_bins": len(g)}
                for feat in ["ntss", "adult_ac_bp", "adult_me3_bp", "adult_ub_bp"]:
                    r[f"rho_{feat}"] = spearmanr(x, g[feat]).statistic
                rows.append(r)
            cm = g[[f"{age}_{l}" for l in LIBS]].corr(method="spearman").to_numpy()
            agree.append({"chrom": ch, "age": age, "min_interlibrary_rho": float(cm[np.triu_indices(6, 1)].min()),
                          "median_interlibrary_rho": float(np.median(cm[np.triu_indices(6, 1)]))})
        agree.append({"chrom": ch, "age": "P13_vs_adult_ctrl",
                      "min_interlibrary_rho": spearmanr(g.P13_ctrl, g.adult_ctrl).statistic,
                      "median_interlibrary_rho": np.nan})
    r = pd.DataFrame(rows)
    a = pd.DataFrame(agree)
    r.to_csv(OUT / "pc1_orientation.tsv", sep="\t", index=False)
    a.to_csv(OUT / "pc1_library_agreement.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print("\nlibrary-chromosome cases with rho_ntss <= 0:", int((r.rho_ntss <= 0).sum()), "of", len(r))
    print("cases with rho_adult_ac_bp <= 0:", int((r.rho_adult_ac_bp <= 0).sum()), "of", len(r))
    print("cases with rho_adult_me3_bp >= 0:", int((r.rho_adult_me3_bp >= 0).sum()), "of", len(r))
    print(r[r.lib.isin(["ctrl", "mut"])].groupby(["age", "lib"])[["rho_ntss", "rho_adult_ac_bp", "rho_adult_me3_bp", "rho_adult_ub_bp"]].agg(["min", "median"]).round(3))
    print("\nmin inter-library rho by age:", a.groupby("age").min_interlibrary_rho.min().round(3).to_dict())
    print(a[a.age == "P13_vs_adult_ctrl"].sort_values("min_interlibrary_rho").head(5).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
