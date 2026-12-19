# research/investigations/prc2_panel/code/segment_signal.py
"""A22 step 1. Sum the 260522 EZH2, SUZ12, JARID2 and RING1B base tracks (`_norm.bw`, RPKM coverage,
duplicates included) over the me3_matching segments (maximal runs of readable autosomal 50 bp bins with
one O1 class, one DiffBind H2AK119ub overlay code and one control-H3K27ac bit).

Output per library: work/retained/opus/prc2_panel/signal/<lib>.npy (signal x bp per segment, float64)
and a summary row with the readable total. Shares are later formed within each library, so the RPKM
scale and any per-library factor cancel.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

SEG = Path("/data2/codex/work/retained/opus/me3_matching_segments")
OUT = Path("/data2/codex/work/retained/opus/prc2_panel/signal")
SRC = Path("/media/rs_256/normalization")
BIN = 50
LIBS = {  # library name -> source file stem (index, antibody, label)
    f"{ab}_{g}{n}": f"sorted_260522_index_{i}_Bap1Math1_adult_{g}_{n}_{ab}_S{71 + i - 29}_L001_aligned_reads.bam_norm.bw"
    for ab, base in [("EZH2", 29), ("SUZ12", 33), ("JARID2", 37), ("RING1B", 41)]
    for (g, n, i) in [("ctrl", 1, base), ("mut", 1, base + 1), ("ctrl", 2, base + 2), ("mut", 2, base + 3)]
}
# Positive controls for the method: base tracks of the three 260810 RING1B controls, made by the same lab
# pipeline in the same format, whose fragment-based enrichment is known (bivalent about 23x territory).
LIBS.update({f"POS_RING1B_260810_ctrl_idx{i}": f"sorted_260810_index_{i}_Bap1Math1_adult_ctrl_RING1B_S{8 + i}_aligned_reads.bam_norm.bw"
             for i in (1, 3, 5)})


def segment_sums(lib):
    path = SRC / LIBS[lib]
    if not path.exists():
        raise FileNotFoundError(path)
    z = np.load(SEG / "binseg.npz")
    nseg = int(pd.read_parquet(SEG / "segments.parquet", columns=["seg"]).seg.max()) + 1
    sums = np.zeros(nseg)
    bw = pyBigWig.open(str(path))
    for c in [k for k in z.keys()]:
        sid = z[c]
        iv = bw.intervals(c)
        if iv is None:
            raise RuntimeError(f"{lib}: no intervals on {c}")
        a = np.array(iv, dtype=np.float64)
        a = a[a[:, 2] != 0]
        s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
        # spread each interval over the 50 bp bins it overlaps, weighting by overlap length
        b0, b1 = s // BIN, (e - 1) // BIN
        nb = b1 - b0 + 1
        idx = np.repeat(b0, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
        lo = np.maximum(np.repeat(s, nb), idx * BIN)
        hi = np.minimum(np.repeat(e, nb), (idx + 1) * BIN)
        w = np.repeat(v, nb) * (hi - lo)
        ok = idx < sid.size
        seg = sid[idx[ok]]
        keep = seg >= 0
        sums += np.bincount(seg[keep], weights=w[ok][keep], minlength=nseg)
    bw.close()
    OUT.mkdir(parents=True, exist_ok=True)
    np.save(OUT / f"{lib}.npy", sums)
    return dict(library=lib, file=str(path), readable_total=float(sums.sum()), n_seg=nseg)


if __name__ == "__main__":
    # usage: segment_signal.py list | <library> | summarize   (the sandbox has no POSIX semaphores, so
    # libraries run as separate processes, e.g. `... list | xargs -P 16 -n 1 python -I segment_signal.py`)
    arg = sys.argv[1]
    if arg == "list":
        print("\n".join(sorted(LIBS)))
        sys.exit(0)
    if arg != "summarize":
        r = segment_sums(arg)
        pd.DataFrame([r]).to_csv(OUT / f"{arg}.summary.tsv", sep="\t", index=False)
        print(r)
        sys.exit(0)
    R = pd.concat([pd.read_csv(OUT / f"{l}.summary.tsv", sep="\t") for l in sorted(LIBS)])
    R.to_csv(OUT / "summary.tsv", sep="\t", index=False)
    print(R.to_string(index=False))
    if (R.readable_total <= 0).any():
        sys.exit("empty library")
