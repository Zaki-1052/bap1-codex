# reviews/opus_audit/chipseeker/verify/code/extract_workbooks.py
"""Independent verifier: read the Output sheet of each of the seven lab ChIPseeker workbooks
(generation B, Nov 2026) and cache the columns needed for verification as parquet in scratch.
Read-only on the lab files. Usage: python -I extract_workbooks.py"""
from pathlib import Path
import datetime as dt
import hashlib
import pandas as pd

SRC = Path("/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind")
OUT = Path("/data2/codex/work/scratch/opus_audit/chipseeker_verify/inputs")
OUT.mkdir(parents=True, exist_ok=True)
LABELS = ["adult_H2AK119ub", "adult_H3K27ac", "adult_H3K27me3", "adult_ATAC",
          "P12_H2AK119ub", "P12_H3K27ac", "P12_H3K27me3"]
COLS = ["seqnames", "start", "end", "width", "Peak_Chr", "Peak_Start", "Peak_End", "Conc_mut", "Conc_ctrl",
        "Fold", "FDR", "annotation", "distanceToTSS", "geneId", "transcriptId"]

print("UTC start", dt.datetime.utcnow().isoformat())
for lab in LABELS:
    p = SRC / f"{lab}_annotated.xlsx"
    sha = hashlib.sha256(p.read_bytes()).hexdigest()
    sheets = pd.read_excel(p, sheet_name=None)
    x = sheets["Output"][COLS].copy()
    x.to_parquet(OUT / f"{lab}.parquet")
    n_up = len(sheets["Upregulated"]); n_dn = len(sheets["Downregulated"])
    print(lab, "sha256", sha, "rows", len(x), "Up sheet", n_up, "Down sheet", n_dn,
          "FDR<.05&Fold>0", int(((x.FDR < .05) & (x.Fold > 0)).sum()),
          "FDR<.05&Fold<0", int(((x.FDR < .05) & (x.Fold < 0)).sum()), flush=True)
print("UTC end", dt.datetime.utcnow().isoformat())
