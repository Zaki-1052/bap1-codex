# paper/read_sources.py
"""Identify the frozen paper inputs. Reconcile the four adult Output sheets with the tested DiffBind peak rows."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import hashlib
import os
from datetime import datetime, timezone

import numpy as np
import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
MARKS = {"K119ub": "H2AK119ub", "K27ac": "H3K27ac", "K27me3": "H3K27me3", "ATAC": "ATAC"}
CHROMS = [f"chr{i}" for i in range(1, 20)]
KEY = ["Peak_Chr", "Peak_Start", "Peak_End"]


def identity(source):
    stat = source.stat()
    with source.open("rb") as h:
        sha = hashlib.file_digest(h, "sha256").hexdigest()
    assert stat.st_mtime_ns == source.stat().st_mtime_ns
    return dict(path=str(source), bytes=stat.st_size, sha256=sha,
                mtime_utc=datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat())


def compare(mark, base, repo, out):
    workbook = base / "reference/diffbind/fullpeak_diffbind" / f"adult_{MARKS[mark]}_annotated.xlsx"
    label = mark if mark != "ATAC" else "ATAC_allATAC"
    original = repo / "mariner_hi-c/peaks/diffbind" / (label + "_diffbind_results_summit_appended_ap.txt")
    files = [identity(s) for s in (workbook, original)]
    w = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    s = w["Output"]
    stated = s.calculate_dimension()
    s.reset_dimensions()  # The sheet metadata can report A1 despite tens of thousands of physical rows.
    rows = s.iter_rows(values_only=True, max_col=14)
    header = list(next(rows))
    assert header[:8] == ["seqnames", "start", "end", "width", "strand", *KEY]
    x = pd.DataFrame(rows, columns=header)
    w.close()
    assert x["FDR"].notna().all() and x["Fold"].notna().all()
    x = x[x.Peak_Chr.isin(CHROMS)].copy()
    assert not x.duplicated(KEY).any()
    r = pd.read_table(original)
    r = r[r.Peak_Chr.isin(CHROMS)]
    assert not r.duplicated(KEY).any()
    for v in [x, r]:
        v["sign"] = np.where(v.FDR < .05, np.sign(v.Fold), 0).astype(int)
    both = x.merge(r, on=KEY, suffixes=["", "_lab"], how="outer", validate="1:1", indicator=True)
    shared = both[both._merge == "both"].copy()
    same_summit = ((shared.seqnames == shared.Summit_Chr) & (shared.start == shared.Summit_Start) &
                   (shared.end == shared.Summit_End))
    delta = (shared.Fold - shared.Fold_lab).abs()
    disagree = shared.sign != shared.sign_lab
    counts = dict(assay=mark, dimension=stated, sheet=len(x), diffbind=len(r), shared=len(shared),
                  only_sheet=len(x)-len(shared), only_diffbind=len(r)-len(shared),
                  missing_hits=int(((both._merge == "right_only") & (both.sign_lab != 0)).sum()),
                  differing_summits=int((~same_summit).sum()), different_calls=int(disagree.sum()),
                  max_Fold_error=delta.max(), max_q_error=(shared.FDR-shared.FDR_lab).abs().max())
    missing = both[(both._merge != "both") | (both.sign != both.sign_lab)].copy()
    missing.insert(0, "assay", mark)
    print(counts, flush=True)
    assert files == [identity(s) for s in (workbook, original)]
    x.to_parquet(out / f"{mark}.parquet", index=False)
    return counts, files, missing


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--paper", type=Path, default=Path("/data2/rs_256/hic/cool/paper"))
    p.add_argument("--repo", type=Path, default=Path(os.environ["REPOS"]))
    p.add_argument("--out", type=Path, default=HERE / "evidence")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True)
    print("openpyxl", openpyxl.__version__, "pandas", pd.__version__, flush=True)
    with ThreadPoolExecutor(2) as pool:
        jobs = [pool.submit(compare, k, args.paper, args.repo, args.out) for k in MARKS]
        records = [j.result() for j in jobs]
    pd.DataFrame([v[0] for v in records]).to_csv(args.out/"workbooks.tsv", sep="\t", index=False)
    pd.DataFrame([x for v in records for x in v[1]]).to_csv(args.out/"workbook_inputs.tsv", sep="\t", index=False)
    pd.concat([v[2] for v in records]).to_csv(args.out/"membership_differences.tsv", sep="\t", index=False)
    print("Read four current paper tables and compared mapped intervals.")
