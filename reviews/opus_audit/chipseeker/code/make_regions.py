# reviews/opus_audit/chipseeker/code/make_regions.py
"""Build the region sets to annotate. Coordinates stay 1-based inclusive as DiffBind wrote them.
Generation B (workbooks; DiffBind summits=TRUE full peaks):
  lab_summit   the 401 bp window the lab annotated (seqnames/start/end)
  summit_1to1  lab window if it is a 401 bp window whose centre lies in its own peak; otherwise the
               401 bp window at the peak midpoint (flag replaced=1)
  midpoint401  401 bp window at the full-peak midpoint for every row
  fullpeak     Peak_Chr/Peak_Start/Peak_End
Generation A (older DiffBind summits=200 tables): window401 = the tested 401 bp window itself.
Writes <scratch>/regions.tsv.gz"""
from pathlib import Path
import numpy as np, pandas as pd

S = Path("/data2/codex/work/scratch/opus_audit/chipseeker")
B = ["adult_H2AK119ub", "adult_H3K27ac", "adult_H3K27me3", "adult_ATAC", "P12_H2AK119ub", "P12_H3K27ac", "P12_H3K27me3"]
A = ["adult_H2AK119ub_v2", "adult_H2AK119ub_v3", "adult_H3K27ac", "adult_H3K27me3", "P12_H3K27ac_0805", "P12_H3K27ac_0514",
     "P12_H3K27me3_0805CT", "P12_H2AK119ub_0805"]


def cls(x):
    return np.where(x.FDR < .05, np.where(x.Fold > 0, "up", "down"), "invariant")


out = []
for lab in B:
    x = pd.read_parquet(S / "inputs" / f"B_{lab}.parquet").reset_index(drop=True)
    base = pd.DataFrame(dict(gen="B", label=lab, row=np.arange(len(x)), cls=cls(x), Fold=x.Fold, FDR=x.FDR,
                             peak_width=x.Peak_End - x.Peak_Start + 1, lab_annotation=x.annotation))
    w = x.end - x.start
    centre = x.start + w // 2
    ok = (w == 400) & (x.seqnames == x.Peak_Chr) & (centre >= x.Peak_Start) & (centre <= x.Peak_End)
    mid = (x.Peak_Start + x.Peak_End) // 2
    geoms = {
        "lab_summit": (x.seqnames, x.start, x.end),
        "summit_1to1": (x.Peak_Chr, np.where(ok, x.start, mid - 200), np.where(ok, x.end, mid + 200)),
        "midpoint401": (x.Peak_Chr, mid - 200, mid + 200),
        "fullpeak": (x.Peak_Chr, x.Peak_Start, x.Peak_End)}
    for g, (c, s, e) in geoms.items():
        d = base.copy()
        d["geometry"], d["chr"], d["start"], d["end"] = g, c.values, np.asarray(s), np.asarray(e)
        d["replaced"] = (~ok).astype(int) if g == "summit_1to1" else 0
        out.append(d)
for lab in A:
    x = pd.read_parquet(S / "inputs" / f"A_{lab}.parquet").reset_index(drop=True)
    d = pd.DataFrame(dict(gen="A", label=lab, row=np.arange(len(x)), cls=cls(x), Fold=x.Fold, FDR=x.FDR,
                          peak_width=x.width, lab_annotation="", geometry="window401", chr=x.seqnames,
                          start=x.start, end=x.end, replaced=0))
    out.append(d)
r = pd.concat(out, ignore_index=True)
bad = r[(r.start < 1) | (r.end < r.start)]
print("rows with start<1 or end<start:", len(bad)); print(bad.head(10).to_string())
assert (r.end >= r.start).all()
r.loc[r.start < 1, "start"] = 1  # midpoint windows near a chromosome start are clipped at base 1
r.to_csv(S / "regions.tsv.gz", sep="\t", index=False)
print(r.groupby(["gen", "label", "geometry"]).size().to_string())
print("summit_1to1 replaced:", r[r.geometry == "summit_1to1"].groupby("label").replaced.sum().to_string())
