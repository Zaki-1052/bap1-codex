# research/reviews/opus_audit/norm_compare/verify/code/export_csif.py
"""Export my own readable 1 kb bin counts (readable fraction >= 0.5) for a ChIPseqSpikeInFree rerun.
Sets: ESC H2AK119ub, ESC H3K27me3, ESC H3K36me2 (4 libraries each), adult H2AK119ub (12 libraries).
"""
from pathlib import Path

import numpy as np
import pandas as pd

CNT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/counts")
OUT = Path("/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in")
LIBS = pd.read_csv("/data2/codex/work/scratch/opus_audit/norm_compare_verify/libs.tsv", sep="\t", dtype=str)
CHROMS = [f"chr{i}" for i in range(1, 20)]


def rf1k(system):
    z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz" if system == "adult"
                else "/data2/codex/work/scratch/opus/esc_control/esc_labels_50bp.npz")
    out = []
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        rd = (lab != 7) if system == "adult" else ((z[f"mask_{c}"] & 1) == 0)
        n = rd.size
        nb = (n + 19) // 20
        pad = np.zeros(nb * 20, dtype=np.float32)
        pad[:n] = rd
        out.append(pad.reshape(nb, 20).mean(axis=1))
    return np.concatenate(out)


for system, mark in [("esc", "H2AK119ub"), ("esc", "H3K27me3"), ("esc", "H3K36me2"), ("adult", "H2AK119ub")]:
    sub = LIBS[(LIBS.system == system) & (LIBS.mark == mark)].reset_index(drop=True)
    rf = rf1k(system)
    M = np.vstack([np.load(CNT / f"{n}.npz")["b1k"] for n in sub.name]).T
    if M.shape[0] != rf.size:
        raise RuntimeError("1 kb length mismatch")
    keep = rf >= 0.5
    pd.DataFrame(M[keep], columns=sub.name).to_csv(OUT / f"csif_{system}_{mark}.tsv.gz", sep="\t", index=False)
    sub.assign(genotype=["mut" if ("Mut" in n or "KO" in n) else "ctrl" for n in sub.name]).to_csv(
        OUT / f"csif_{system}_{mark}_libs.tsv", sep="\t", index=False)
    print(system, mark, int(keep.sum()), M[keep].sum(axis=0).tolist(), flush=True)
