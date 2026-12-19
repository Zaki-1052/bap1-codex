# reviews/paper_supplement/extract.py
"""Read complete P12 DiffBind output sheets. Excel's declared dimension is only A1."""
from pathlib import Path
import hashlib
import os
import sys

import openpyxl
import pandas as pd
import pyarrow

root = Path(sys.argv[1])
scratch = Path(os.environ["TMPDIR"])
print(sys.version, openpyxl.__version__, pd.__version__, pyarrow.__version__)
for mark in ("H3K27ac", "H3K27me3", "H2AK119ub"):
    path = root / "reference/diffbind/fullpeak_diffbind" / f"P12_{mark}_annotated.xlsx"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    doc = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = doc["Output"]
    print(mark, "declared dimensions", sheet.calculate_dimension())
    sheet.reset_dimensions()
    rows = sheet.iter_rows(max_col=14, values_only=True)
    df = pd.DataFrame(rows, columns=next(rows))
    doc.close()
    print(df.shape, df.isna().sum().to_dict(), "duplicate peaks",
          int(df.duplicated(["Peak_Chr", "Peak_Start", "Peak_End"]).sum()))
    df.to_parquet(scratch / f"{digest}.parquet", index=False)
