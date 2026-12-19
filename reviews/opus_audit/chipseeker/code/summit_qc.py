# reviews/opus_audit/chipseeker/code/summit_qc.py
"""Check the summit-window assignment behind the lab's ChIPseeker annotation (generation B workbooks).
A full peak's own DiffBind summit lies inside it, so its 401 bp window centre must lie inside the peak.
select='first' on position-sorted summits returns the leftmost overlapping window, which belongs to the
previous peak when that peak's summit is within 200 bp of the current peak's start.
Writes results/summit_qc.tsv and a per-row flag parquet in scratch."""
from pathlib import Path
import numpy as np, pandas as pd

S = Path("/data2/codex/work/scratch/opus_audit/chipseeker/inputs")
R = Path(__file__).resolve().parents[1] / "results"
LABELS = ["adult_H2AK119ub", "adult_H3K27ac", "adult_H3K27me3", "adult_ATAC", "P12_H2AK119ub", "P12_H3K27ac", "P12_H3K27me3"]


def classify(x):
    return np.where(x.FDR < .05, np.where(x.Fold > 0, "up", "down"), "invariant")


def flags(x, sc, ss, se):
    w = x[se] - x[ss]  # DiffBind 1-based inclusive starts written as-is: 401 bp window gives end-start = 400
    centre = x[ss] + w // 2
    inside = (x[sc] == x.Peak_Chr) & (centre >= x.Peak_Start) & (centre <= x.Peak_End)
    contained = (x[sc] == x.Peak_Chr) & (x[ss] >= x.Peak_Start) & (x[se] <= x.Peak_End)
    dup = x.duplicated([sc, ss, se], keep=False)
    return pd.DataFrame(dict(win_width=w + 1, centre_inside=inside, window_contained=contained, shared_window=dup))


rows, keep = [], []
for lab in LABELS:
    x = pd.read_parquet(S / f"B_{lab}.parquet")
    x["cls"] = classify(x)
    f = flags(x, "seqnames", "start", "end")
    x = pd.concat([x.reset_index(drop=True), f], axis=1)
    x["peak_width"] = x.Peak_End - x.Peak_Start + 1
    x["label"] = lab
    keep.append(x[["label", "seqnames", "start", "end", "Peak_Chr", "Peak_Start", "Peak_End", "peak_width", "Fold", "FDR",
                   "cls", "annotation", "win_width", "centre_inside", "window_contained", "shared_window"]])
    for c, g in [("all", x)] + list(x.groupby("cls")):
        rows.append(dict(source="workbook", label=lab, cls=c, n=len(g), window_401=int((g.win_width == 401).sum()),
                         window_other=int((g.win_width != 401).sum()), centre_outside_peak=int((~g.centre_inside).sum()),
                         shared_window=int(g.shared_window.sum()), median_peak_width=float(g.peak_width.median()),
                         peak_width_gt_401=int((g.peak_width > 401).sum())))
    if lab.startswith("adult"):
        t = pd.read_parquet(S / f"T_{lab}.parquet")
        t["cls"] = classify(t)
        ns = t[t.Summit_Chr.isna()]
        t2 = t[t.Summit_Chr.notna()].copy()
        for c in ("Summit_Start", "Summit_End"):
            t2[c] = t2[c].astype(int)
        ft = flags(t2.reset_index(drop=True), "Summit_Chr", "Summit_Start", "Summit_End")
        rows.append(dict(source="text_export", label=lab, cls="all", n=len(t), no_summit=len(ns),
                         no_summit_up=int((ns.cls == "up").sum()), no_summit_down=int((ns.cls == "down").sum()),
                         window_401=int((ft.win_width == 401).sum()), window_other=int((ft.win_width != 401).sum()),
                         centre_outside_peak=int((~ft.centre_inside).sum()), shared_window=int(ft.shared_window.sum())))
        # rows in the text export but absent from the workbook, by key
        key = ["Peak_Chr", "Peak_Start", "Peak_End"]
        m = t.merge(x[key], on=key, how="left", indicator=True)
        rows.append(dict(source="text_not_in_workbook", label=lab, cls="all", n=int((m._merge == "left_only").sum())))
q = pd.DataFrame(rows)
q.to_csv(R / "summit_qc.tsv", sep="\t", index=False)
pd.concat(keep).to_parquet(S.parent / "workbook_rows.parquet", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(q.to_string(index=False))
