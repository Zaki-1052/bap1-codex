# research/reviews/opus_audit/gst_young/code/summary.py
"""Collect result tables into results/summary_calls.tsv and print markdown tables used in README.md."""
from pathlib import Path

import pandas as pd


def md(df):
    """Minimal markdown table (tabulate is not installed)."""
    df = df.reset_index()
    cols = [str(c) for c in df.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |")
    return "\n".join(out)


RES = Path(__file__).resolve().parents[1] / "results"
parts = [pd.read_csv(f, sep="\t") for f in sorted(RES.glob("calls_*.tsv"))]
C = pd.concat(parts, ignore_index=True)
C.to_csv(RES / "summary_calls.tsv", sep="\t", index=False)
order = ["adult14", "adult14_run", "adult16_run", "a250917_5v5", "a250724_2v2", "P13_5v5", "P12_2v2", "young7v7_run"]
for m in C.method.unique():
    x = C[C.method == m].copy()
    x["cell"] = x.n_calls.astype(int).astype(str) + " (" + x.up.astype(int).astype(str) + "/" + x.down.astype(int).astype(str) + ")"
    t = x.pivot(index="design", columns="set", values="cell").reindex(order)
    print(f"\n{m}: calls FDR<0.05 (up/down)\n")
    print(md(t))
    if m.startswith("edgeR"):
        d = x.pivot(index="design", columns="set", values="common_disp").reindex(order)
        print(f"\n{m}: common dispersion\n")
        print(md(d.round(4)))
pw = RES / "power_adult.tsv"
if pw.exists():
    P = pd.read_csv(pw, sep="\t")
    s = P.groupby("design").n_calls.describe(percentiles=[.1, .5, .9])
    s["frac_zero"] = P.groupby("design").n_calls.apply(lambda v: (v == 0).mean())
    print("\npower (adult regions, DESeq2 DiffBind-equivalent)\n")
    print(md(s.round(1)))
