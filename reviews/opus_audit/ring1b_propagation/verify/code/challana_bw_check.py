# research/reviews/opus_audit/ring1b_propagation/verify/code/challana_bw_check.py
"""Verifier check of RP4: recompute mean RING1B signal at the Challana heatmap regions directly from the
symlinked bigWigs (pyBigWig), center +-2 kb, instead of reading the deepTools matrices."""
import glob
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
base = Path("/data2/rs_256/genomewide_plots/Challana")
bw = {k: pyBigWig.open(str(base / f"Ring1B/Ring1B_{k}.bw")) for k in ["ctrl", "mut"]}
rows = []
for bed in sorted(glob.glob(str(base / "outputs/Ring1B_*/Ring1B_*.bed"))):
    b = pd.read_csv(bed, sep="\t", header=None, comment="#")
    s = {k: [] for k in bw}
    for ch, a, e in zip(b[0], b[1], b[2]):
        c = (int(a) + int(e)) // 2
        for k, h in bw.items():
            v = np.nan_to_num(np.array(h.values(ch, max(0, c - 2000), c + 2000), dtype=float))
            s[k].append(v.mean())
    mc, mm = np.mean(s["ctrl"]), np.mean(s["mut"])
    rows.append({"bed": Path(bed).name, "regions": len(b), "mean_ctrl": mc, "mean_mut": mm, "log2_mut_ctrl": np.log2(mm / mc)})
R = pd.DataFrame(rows); print(R.to_string(index=False))
R.to_csv(Path(__file__).resolve().parents[1] / "results/challana_bw_check.tsv", sep="\t", index=False, float_format="%.4f")
