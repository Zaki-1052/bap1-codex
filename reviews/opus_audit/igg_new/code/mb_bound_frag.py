# research/reviews/opus_audit/igg_new/code/mb_bound_frag.py
"""O4 redone with the IgG shape: b <= s_k / g_k for every 1 Mb window k, where s_k is the control H2AK119ub
enrichment over territory from MAPQ>=30 unique fragments (O4's own per-window table, windows >= 55% readable,
Cre regions excluded) and g_k the IgG enrichment over territory in the same window (bigWig coverage).
Low quantiles of s_k/g_k bound the background fraction b if the IgG shape is the background shape.

Also checks whether the IgG bigWig behaves like MAPQ-filtered data: in windows where every MAPQ>=30 H2AK119ub
library is nearly empty (enrichment < 0.2 in all 12), is IgG also nearly empty, and is the plotted (coverage)
H2AK119ub track?
Outputs: results/mb_bound_frag.tsv, results/mb_bound_frag_windows.tsv.gz, results/mb_lowmap_check.tsv
"""
import datetime
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
O4 = Path("/data2/codex/research/investigations/ub_composition/results/background_bound_windows_0.55.tsv.gz")


def main():
    print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
    T = pd.read_csv(OUT / "mb_table.tsv.gz", sep="\t")
    # O4 excluded chr8:30-43 Mb (haplotype block) and two small Cre windows from totals; drop chr8 Mb 30-42 here
    cre = (T.chrom == "chr8") & (T.mb >= 30) & (T.mb <= 42)
    T = T[~cre].set_index(["chrom", "mb"])
    E = pd.read_csv(O4, sep="\t").pivot_table(index=["chrom", "mb"], columns="name", values="enrichment")
    ctrls = [c for c in E.columns if "Ctrl" in c]
    muts = [c for c in E.columns if "Mut" in c]
    terr = T.readable_bp / T.readable_bp.sum()
    G = pd.DataFrame({g: (T[f"r_{g}"] / T[f"r_{g}"].sum()) / terr for g in ["IgGnegCtrl1", "IgGnegCtrl2"]})
    COV = pd.DataFrame({n: (T[f"r_{n}"] / T[f"r_{n}"].sum()) / terr for n in
                        [f"H2AK119ubCtrl{i}" for i in range(1, 7)] + [f"H2AK119ubMut{i}" for i in range(1, 7)]})
    J = E.join(G, how="inner").join(COV, how="inner")
    print("windows in O4 set:", len(E), "joined:", len(J))
    rows = []
    for g in ["IgGnegCtrl1", "IgGnegCtrl2", "territory"]:
        for s in ctrls + muts:
            ratio = J[s] / (J[g] if g != "territory" else 1.0)
            rows.append(dict(shape=g, library=s, genotype="ctrl" if s in ctrls else "mut", n=len(ratio),
                             minimum=ratio.min(), q005=ratio.quantile(0.005), q01=ratio.quantile(0.01),
                             q05=ratio.quantile(0.05), median=ratio.median()))
    B = pd.DataFrame(rows)
    B.to_csv(OUT / "mb_bound_frag.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(B.round(3).to_string(index=False))
    print("\ncontrol-library summary (median over the six controls):")
    print(B[B.genotype == "ctrl"].groupby("shape")[["minimum", "q005", "q01", "q05", "median"]].median().round(3).to_string())
    J["ub_frag_ctrl_mean"] = J[ctrls].mean(axis=1)
    J["ub_cov_ctrl_mean"] = J[[f"H2AK119ubCtrl{i}" for i in range(1, 7)]].mean(axis=1)
    J["IgG_mean"] = J[["IgGnegCtrl1", "IgGnegCtrl2"]].mean(axis=1)
    J["s_over_g"] = J.ub_frag_ctrl_mean / J.IgG_mean
    J.to_csv(OUT / "mb_bound_frag_windows.tsv.gz", sep="\t")
    low = J.sort_values("s_over_g").head(25)[["ub_frag_ctrl_mean", "ub_cov_ctrl_mean", "IgGnegCtrl1", "IgGnegCtrl2", "s_over_g"]]
    print("\nlowest 25 windows by mean control fragment enrichment / mean IgG enrichment:\n", low.round(3).to_string())
    # MAPQ behaviour check: windows nearly empty in every MAPQ>=30 ub library
    empty = (J[ctrls + muts] < 0.2).all(axis=1)
    chk = pd.DataFrame({"n_windows": [int(empty.sum())],
                        "IgG1_enrich_median": [J.loc[empty, "IgGnegCtrl1"].median()],
                        "IgG2_enrich_median": [J.loc[empty, "IgGnegCtrl2"].median()],
                        "ub_cov_ctrl_enrich_median": [J.loc[empty, "ub_cov_ctrl_mean"].median()],
                        "ub_frag_ctrl_enrich_median": [J.loc[empty, "ub_frag_ctrl_mean"].median()]})
    chk.to_csv(OUT / "mb_lowmap_check.tsv", sep="\t", index=False)
    print("\nwindows with all 12 MAPQ>=30 ub libraries < 0.2 enrichment:\n", chk.round(3).to_string(index=False))
    print("\ncorrelation across windows (log): IgG_mean vs ub_frag_ctrl_mean %.3f; ub_cov vs ub_frag %.3f" %
          (np.corrcoef(np.log(J.IgG_mean), np.log(J.ub_frag_ctrl_mean))[0, 1], np.corrcoef(np.log(J.ub_cov_ctrl_mean), np.log(J.ub_frag_ctrl_mean))[0, 1]))
    print("UTC done", datetime.datetime.now(datetime.timezone.utc).isoformat())


if __name__ == "__main__":
    main()
