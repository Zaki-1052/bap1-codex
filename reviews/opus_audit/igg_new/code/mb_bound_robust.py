# research/reviews/opus_audit/igg_new/code/mb_bound_robust.py
"""Sensitivity of the IgG-shape megabase bound (mb_bound_frag.py) to IgG artifact pileups and to mappability.
The IgG bigWig contains high pileups (top 10 kb windows are classic mm10 high-signal artifact regions) and
signal in windows that have almost no MAPQ>=30 fragments in any H2AK119ub library (so the IgG track is not
MAPQ>=30 filtered). Variants:
  capped10kb   IgG 10 kb readable-signal densities capped at the track's 99.9th percentile before summing to 1 Mb
  no_blacklist also drop 1 Mb windows touching the lab blacklist (250123blacklist.bed)
  mappable     also drop windows where the six control MAPQ>=30 libraries average < 0.3 enrichment
Outputs results/mb_bound_robust.tsv.
"""
import datetime
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/igg_new")
O4 = Path("/data2/codex/research/investigations/ub_composition/results/background_bound_windows_0.55.tsv.gz")
BL = "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed"


def main():
    print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
    K = pd.read_parquet(SCR / "bins10kb.parquet")
    K = K[~((K.chrom == "chr8") & (K.kb10 >= 3000) & (K.kb10 < 4300))]   # Cre haplotype block, as O4
    K["mb"] = K.kb10 // 100
    E = pd.read_csv(O4, sep="\t").pivot_table(index=["chrom", "mb"], columns="name", values="enrichment")
    ctrls = [c for c in E.columns if "Ctrl" in c]
    bl = pd.read_csv(BL, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
    bl_mb = set()
    for c, s, e in bl.itertuples(index=False):
        for m in range(s // 1_000_000, (e - 1) // 1_000_000 + 1):
            bl_mb.add((c, m))
    rows = []
    for variant in ["uncapped", "capped10kb", "capped10kb_no_blacklist", "capped10kb_no_blacklist_mappable"]:
        G = {}
        for g in ["IgGnegCtrl1", "IgGnegCtrl2"]:
            x = K[g].to_numpy().astype(float)
            if variant != "uncapped":
                dens = np.where(K.readable_bp > 0, x / np.maximum(K.readable_bp, 1), 0)
                cap = np.quantile(dens[K.readable_bp >= 5000], 0.999)
                x = np.minimum(dens, cap) * K.readable_bp.to_numpy()
            mbsum = pd.Series(x, index=pd.MultiIndex.from_frame(K[["chrom", "mb"]])).groupby(level=[0, 1]).sum()
            rbp = K.groupby(["chrom", "mb"]).readable_bp.sum()
            G[g] = (mbsum / mbsum.sum()) / (rbp / rbp.sum())
        J = E.join(pd.DataFrame(G), how="inner")
        if "no_blacklist" in variant:
            J = J[[idx not in bl_mb for idx in J.index]]
        if "mappable" in variant:
            J = J[J[ctrls].mean(axis=1) >= 0.3]
        for g in ["IgGnegCtrl1", "IgGnegCtrl2", "territory"]:
            for s in ctrls:
                ratio = J[s] / (J[g] if g != "territory" else 1.0)
                rows.append(dict(variant=variant, shape=g, library=s, n=len(ratio), minimum=ratio.min(),
                                 q005=ratio.quantile(0.005), q01=ratio.quantile(0.01), q05=ratio.quantile(0.05)))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "mb_bound_robust.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(R.groupby(["variant", "shape"])[["n", "minimum", "q005", "q01", "q05"]].median().round(3).to_string())
    print("UTC done", datetime.datetime.now(datetime.timezone.utc).isoformat())


if __name__ == "__main__":
    main()
