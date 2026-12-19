# research/reviews/opus_audit/code_main/code/temporal_recount_p12.py
"""Recount the 16 P12 libraries of temporal_order (H2AK119ubEarly*, H3K27acEarly*) from the corrected
full-pair fragment files, with exactly the counting rule of temporal.py (unique MAPQ>=30 fragments,
midpoint in [start, end) of each control H3K27ac consensus peak; readable total = midpoints in label
classes 0-6). Adult columns are copied unchanged from temporal_order/results/peak_counts.tsv.gz
(adult fragment files are not affected by the bam_fragments.py defect).
Writes peak_counts.tsv.gz, libraries.tsv and element_effects.tsv.gz (base_ok only is needed downstream)
to OUT_DIR, for temporal_audit.py and panelD_audit.py.
Usage: python temporal_recount_p12.py FIXED_FRAG_DIR OUT_DIR
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

FIX, OUT = Path(sys.argv[1]), Path(sys.argv[2])
T = Path("/data2/codex/research/investigations/temporal_order/results")
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PEAKS = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
CHROMS = [f"chr{i}" for i in range(1, 20)]
BIN = 50


def count(path, peaks_by_chr, lab):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    counts, readable = [], 0
    for chrom in CHROMS:
        sub = t[t.ch == int(chrom[3:])]
        mid = sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2
        b = np.minimum(mid // BIN, lab[chrom].size - 1)
        readable += int((lab[chrom][b] < 7).sum())
        p = peaks_by_chr[chrom]
        mid.sort()
        counts.append(pd.Series(np.searchsorted(mid, p.end.to_numpy(), "left") - np.searchsorted(mid, p.start.to_numpy(), "left"), index=p.index))
    return pd.concat(counts), readable


OUT.mkdir(parents=True, exist_ok=True)
peaks = pd.read_csv(PEAKS, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
peaks = peaks[peaks.chrom.isin(CHROMS)].reset_index(drop=True)
peaks["id"] = peaks.chrom + ":" + peaks.start.astype(str) + "-" + peaks.end.astype(str)
peaks_by_chr = {c: peaks[peaks.chrom == c].sort_values("start") for c in CHROMS}
z = np.load(LAB)
lab = {c: z[f"lab_{c}"] for c in CHROMS}
C0 = pd.read_csv(T / "peak_counts.tsv.gz", sep="\t", index_col=0)
L0 = pd.read_csv(T / "libraries.tsv", sep="\t", dtype={"date": str})
if list(C0.index) != list(peaks.id):
    raise RuntimeError("peak order differs from the original count matrix")
C, L = C0.copy(), L0.copy()
for i, r in L0[L0.age == "P12"].iterrows():
    path = FIX / f"{r['name']}.parquet"
    c, tot = count(path, peaks_by_chr, lab)
    C[r["name"]] = c.loc[peaks.index].to_numpy()
    L.loc[i, "path"] = str(path)
    L.loc[i, "readable_total"] = tot
    print(datetime.now(timezone.utc).isoformat(), r["name"], "readable", tot, "orig", r.readable_total,
          "ratio", round(tot / r.readable_total, 4), "peak count ratio", round(c.sum() / C0[r["name"]].sum(), 4), flush=True)
C.to_csv(OUT / "peak_counts.tsv.gz", sep="\t")
L.to_csv(OUT / "libraries.tsv", sep="\t", index=False)
E0 = pd.read_csv(T / "element_effects.tsv.gz", sep="\t", index_col=0)
E0[["base_ok"]].to_csv(OUT / "element_effects.tsv.gz", sep="\t")
