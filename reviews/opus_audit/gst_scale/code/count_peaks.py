# research/reviews/opus_audit/gst_scale/code/count_peaks.py
"""Recount fragments in the 202,650 adult GST DiffBind windows (MeCP2_annotated.txt) for all 30 GST libraries.

Windows: DiffBind GRanges are 1-based closed; converted to 0-based half-open [start-1, end). Autosomes only
(fragment HDF5 files hold autosomes only); chrX/chrY/random contigs are dropped (3,128 windows).
Filters written: q15 (MAPQ>=15, duplicates kept; DiffBind defaults mapQCth=15, bRemoveDuplicates=FALSE),
q30u (MAPQ>=30, unique endpoints; Opus share rule), q0 (all proper pairs).
Output: work/scratch/opus_audit/gst_scale/peak_counts_<filter>.parquet (rows = windows, cols = tracks)
        results/peak_windows.tsv.gz (window table with the lab's Fold/FDR/Conc columns)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from frags import load, count_table, AUT

RES = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale")
ANN = "/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt"

pk = pd.read_csv(ANN, sep="\t", quoting=3, low_memory=False)  # quoting=3: no quote handling (R quote="")
n0 = len(pk)
assert n0 == 202650, n0
pk["chrom"] = pk.seqnames
pk["a"] = pk.start.astype(np.int64) - 1
pk["b"] = pk.end.astype(np.int64)
assert (pk.b - pk.a == pk.width).all()
pk["peak_id"] = np.arange(n0)
keep = pk.chrom.isin(AUT)
print("windows", n0, "autosomal", int(keep.sum()), flush=True)
pk = pk[keep].reset_index(drop=True)
cols = ["peak_id", "chrom", "a", "b", "Conc", "Conc_mut", "Conc_ctrl", "Fold", "p.value", "FDR", "annotation",
        "distanceToTSS", "SYMBOL", "geneStart", "geneEnd", "geneStrand"]
pk[cols].to_csv(RES / "peak_windows.tsv.gz", sep="\t", index=False)

lib = pd.read_csv(RES / "lib_table.tsv", sep="\t")
mats = {k: {} for k in ("q15", "q30u", "q0")}
for r in lib.itertuples():
    for k, (q, u) in {"q15": (15, False), "q30u": (30, True), "q0": (0, False)}.items():
        fr = load(r.h5, minq=q, unique=u)
        mats[k][r.track] = count_table(fr, pk).astype(np.int64)
    print(r.track, {k: int(mats[k][r.track].sum()) for k in mats}, flush=True)
for k, m in mats.items():
    M = pd.DataFrame(m); M.insert(0, "peak_id", pk.peak_id.values)
    M.to_parquet(SCR / f"peak_counts_{k}.parquet", index=False)
print("done", flush=True)
