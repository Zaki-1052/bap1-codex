# research/reviews/opus_audit/upstream/code/diffbind_overlay_check.py
"""Audit check (upstream unit, item 4): which DiffBind run and thresholds produced the adult
H2AK119ub full-peak overlays used by Opus (repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed)?

Reads the full-peak workbook (paper/reference/diffbind/fullpeak_diffbind/adult_H2AK119ub_annotated.xlsx,
Output sheet), classifies rows by FDR < 0.05 and sign(Fold), and compares with the three BEDs as written
(DiffBind one-based inclusive coordinates, per research/memory/fullpeaks.md). Also lists the workbook's
sheets and the per-sample columns that identify the input libraries.
Output: results/diffbind_overlay_check.tsv
"""
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

WB = Path("/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_H2AK119ub_annotated.xlsx")
BEDS = {k: Path(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed") for k in ["up", "down", "invariant"]}
OUT = Path(__file__).resolve().parents[1] / "results"
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"]


def main():
    w = openpyxl.load_workbook(WB, read_only=True, data_only=True)
    print("sheets:", w.sheetnames)
    s = w["Output"]
    s.reset_dimensions()
    rows = s.iter_rows(values_only=True)
    header = list(next(rows))
    print("Output header:", header)
    x = pd.DataFrame(rows, columns=header)
    for name in w.sheetnames:
        if name == "Output":
            continue
        sh = w[name]
        sh.reset_dimensions()
        vals = list(sh.iter_rows(values_only=True, max_row=25))
        print(f"--- sheet {name}: first rows")
        for v in vals[:25]:
            print("   ", [c for c in v if c is not None][:12])
    w.close()
    x = x[x.Peak_Chr.notna()]
    x["cls"] = np.where(x.FDR < 0.05, np.where(x.Fold > 0, "up", "down"), "invariant")
    out = []
    for k, p in BEDS.items():
        b = pd.read_csv(p, sep="\t", header=None, names=["chrom", "start", "end"])
        key_b = set(zip(b.chrom, b.start, b.end))
        sub = x[x.cls == k]
        key_x = set(zip(sub.Peak_Chr, sub.Peak_Start.astype(int), sub.Peak_End.astype(int)))
        key_all = set(zip(x.Peak_Chr, x.Peak_Start.astype(int), x.Peak_End.astype(int)))
        r = dict(cls=k, bed_rows=len(b), bed_autosomal=int(b.chrom.isin(CHROMS[:19]).sum()),
                 workbook_rows_in_class=len(sub), workbook_rows_in_class_autosomal=int(sub.Peak_Chr.isin(CHROMS[:19]).sum()),
                 bed_rows_matching_class=len(key_b & key_x), bed_rows_in_workbook_any_class=len(key_b & key_all),
                 class_rows_missing_from_bed=len(key_x - key_b),
                 fold_min=float(sub.Fold.min()), fold_max=float(sub.Fold.max()), fdr_max=float(sub.FDR.max()))
        out.append(r)
        print(r)
    pd.DataFrame(out).to_csv(OUT / "diffbind_overlay_check.tsv", sep="\t", index=False)
    print("total workbook rows", len(x), "chroms", sorted(x.Peak_Chr.unique())[:30])


if __name__ == "__main__":
    main()
