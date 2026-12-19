# research/reviews/opus_audit/gst_scale/verify/code/v_heldout_beds.py
"""Write autosomal BEDs (0-based half-open, merged later with bedtools) of the lab's adult DiffBind windows:
all windows, UP (FDR < 0.05, Fold > 0) and DOWN (FDR < 0.05, Fold < 0). The table's start/end are 1-based
closed (width 401 = end - start + 1), so BED start = start - 1.
These lab sets were selected on 250724 + 250917 libraries (14); P12, P13 and the adult 260404 pair are held out."""
from pathlib import Path
import numpy as np, pandas as pd
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
p = pd.read_csv("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3,
                usecols=["seqnames", "start", "end", "width", "Fold", "FDR"])
assert (p.end - p.start + 1 == p.width).all()
p = p[p.seqnames.isin([f"chr{i}" for i in range(1, 20)])].copy()
p["s0"] = p.start - 1
for name, m in (("all", np.ones(len(p), bool)), ("up", (p.FDR < 0.05) & (p.Fold > 0)), ("down", (p.FDR < 0.05) & (p.Fold < 0))):
    d = p[m].sort_values(["seqnames", "s0"])
    d[["seqnames", "s0", "end"]].to_csv(SCR / f"win_{name}.bed", sep="\t", header=False, index=False)
    print(name, len(d))
