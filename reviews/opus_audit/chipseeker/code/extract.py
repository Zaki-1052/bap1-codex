# reviews/opus_audit/chipseeker/code/extract.py
"""Read the lab's ChIPseeker-annotated DiffBind workbooks (Output sheet = all tested peaks) and the
older summits=200 DiffBind tables into parquet for the annotation audit. Read-only on lab files.
Writes: <scratch>/inputs/*.parquet and results/inputs_inventory.tsv (path, sha256, rows, sheet counts)."""
import argparse, hashlib, sys
from pathlib import Path
from datetime import datetime, timezone
import numpy as np, pandas as pd, openpyxl

WB = Path("/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind")
WORKBOOKS = {  # unit label -> workbook (generation B: DiffBind summits=TRUE full peaks + 401 bp summit annotation)
    "adult_H2AK119ub": "adult_H2AK119ub_annotated.xlsx", "adult_H3K27ac": "adult_H3K27ac_annotated.xlsx",
    "adult_H3K27me3": "adult_H3K27me3_annotated.xlsx", "adult_ATAC": "adult_ATAC_annotated.xlsx",
    "P12_H2AK119ub": "P12_H2AK119ub_annotated.xlsx", "P12_H3K27ac": "P12_H3K27ac_annotated.xlsx",
    "P12_H3K27me3": "P12_H3K27me3_annotated.xlsx"}
DPA = Path("/data2/rs_256/workdir/DPA")
GEN_A = {  # generation A: DiffBind default summits=200, every tested row is a 401 bp window; headerless
    "adult_H2AK119ub_v2": DPA / "fin_forfigures/H2AK119ub_adult_BAP1_v2/H2AK119ub_adult_BAP1_v2_diffbind_results.txt",
    "adult_H2AK119ub_v3": DPA / "fin_forfigures/H2AK119ub_adult_BAP1_v3/H2AK119ub_adult_BAP1_v3_diffbind_results.txt",
    "adult_H3K27ac": DPA / "fin_forfigures/H3K27ac_adult_BAP1/H3K27ac_adult_BAP1_diffbind_results.txt",
    "adult_H3K27me3": DPA / "fin_forfigures/H3K27me3_adult_BAP1/H3K27me3_adult_BAP1_diffbind_results.txt",
    "P12_H3K27ac_0805": DPA / "early/K27ac_P12_08052025/K27ac_P12_08052025_diffbind_results.txt",
    "P12_H3K27ac_0514": DPA / "early/H3K27ac_early_BAP1/H3K27ac_early_BAP1_diffbind_results.txt",
    "P12_H3K27me3_0805CT": DPA / "early/K27me3_P12_08052025_CT/K27me3_P12_08052025_CT_diffbind_results.txt",
    "P12_H2AK119ub_0805": DPA / "early/K119ub_P12_08052025/K119ub_P12_08052025_diffbind_results.txt"}
GEN_A_COLS = ["seqnames", "start", "end", "width", "strand", "Conc", "Conc_mut", "Conc_ctrl", "Fold", "p.value", "FDR"]
TEXT = Path("/data2/codex/repos/mariner_hi-c/peaks/diffbind")
TEXT_EXPORTS = {"adult_H2AK119ub": "K119ub", "adult_H3K27ac": "K27ac", "adult_H3K27me3": "K27me3", "adult_ATAC": "ATAC_allATAC"}


def sha(p):
    with open(p, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def read_sheet(ws):
    ws.reset_dimensions()  # sheet metadata can claim A1
    rows = ws.iter_rows(values_only=True)
    header = list(next(rows))
    return pd.DataFrame(rows, columns=header)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    inv = []
    for label, name in WORKBOOKS.items():
        p = WB / name
        h = sha(p)
        w = openpyxl.load_workbook(p, read_only=True, data_only=True)
        sheets = {s.title: read_sheet(s) for s in w.worksheets}
        w.close()
        x = sheets["Output"]
        x = x.dropna(how="all")
        assert x["FDR"].notna().all() and x["Fold"].notna().all(), label
        # consistency of the lab's class sheets with Output
        sig = x[x.FDR < 0.05]
        n_up, n_dn = int((sig.Fold > 0).sum()), int((sig.Fold < 0).sum())
        rec = dict(set="B_workbook", label=label, path=str(p), sha256=h, rows=len(x), fdr_up=n_up, fdr_down=n_dn,
                   sheets=";".join(f"{k}:{len(v.dropna(how='all'))}" for k, v in sheets.items()))
        for k in ("Upregulated", "Downregulated"):
            if k in sheets:
                s = sheets[k].dropna(how="all")
                rec[f"sheet_{k}"] = len(s)
        x.to_parquet(out / f"B_{label}.parquet", index=False)
        inv.append(rec)
        print(rec, flush=True)
    for label, p in GEN_A.items():
        x = pd.read_table(p, header=None)
        if isinstance(x.iloc[0, 1], str):  # tolerate a header line if present
            x = pd.read_table(p)
        else:
            assert x.shape[1] == len(GEN_A_COLS), (label, x.shape)
            x.columns = GEN_A_COLS
        assert x["FDR"].notna().all()
        rec = dict(set="A_summits200", label=label, path=str(p), sha256=sha(p), rows=len(x),
                   fdr_up=int(((x.FDR < .05) & (x.Fold > 0)).sum()), fdr_down=int(((x.FDR < .05) & (x.Fold < 0)).sum()),
                   widths=";".join(map(str, sorted(x.width.unique())[:5])))
        x.to_parquet(out / f"A_{label}.parquet", index=False)
        inv.append(rec); print(rec, flush=True)
    for label, stem in TEXT_EXPORTS.items():
        p = TEXT / f"{stem}_diffbind_results_summit_appended_ap.txt"
        x = pd.read_table(p)
        rec = dict(set="B_text_export", label=label, path=str(p), sha256=sha(p), rows=len(x),
                   fdr_up=int(((x.FDR < .05) & (x.Fold > 0)).sum()), fdr_down=int(((x.FDR < .05) & (x.Fold < 0)).sum()),
                   no_summit=int(x.Summit_Chr.isna().sum()))
        x.to_parquet(out / f"T_{label}.parquet", index=False)
        inv.append(rec); print(rec, flush=True)
    return pd.DataFrame(inv)


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--scratch", type=Path, default=Path("/data2/codex/work/scratch/opus_audit/chipseeker/inputs"))
    a.add_argument("--results", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    args = a.parse_args()
    print("UTC start", datetime.now(timezone.utc).isoformat(), "pandas", pd.__version__, "openpyxl", openpyxl.__version__)
    inv = main(args.scratch)
    inv.to_csv(args.results / "inputs_inventory.tsv", sep="\t", index=False)
    print("UTC end", datetime.now(timezone.utc).isoformat())
