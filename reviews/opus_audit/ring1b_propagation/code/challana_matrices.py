# research/reviews/opus_audit/ring1b_propagation/code/challana_matrices.py
"""Read the lab's deepTools matrices behind the RING1B aggregate heatmaps that resemble manuscript Figure S2C/S2E
(/data2/rs_256/genomewide_plots/Challana/outputs/Ring1B_*/matrix_*.gz, May 27, 2026). Their sample labels are
'Ring1B_ctrl' and 'Ring1B_mut'; the bigWig symlinks in /data2/rs_256/genomewide_plots/Challana/Ring1B/ point to
the percentile-normalized (rnorm) tracks of 260430 index 9 (ctrl) and 10 (mut), i.e. pair p4. The link from the
matrices to those files is by label and symlink only; no computeMatrix command line was found.
Reports the mutant/control ratio of mean signal over all bins and over the central third of bins.
"""
import glob
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
rows = []
for f in sorted(glob.glob("/data2/rs_256/genomewide_plots/Challana/outputs/Ring1B_*/matrix_*.gz")):
    with gzip.open(f, "rt") as h:
        head = json.loads(h.readline()[1:])
        m = pd.read_csv(h, sep="\t", header=None)
    vals = m.iloc[:, 6:].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    b = head["sample_boundaries"]
    labels = head["sample_labels"]
    assert len(labels) == 2 and vals.shape[1] == b[-1]
    per = {lab: vals[:, b[i]:b[i + 1]] for i, lab in enumerate(labels)}
    nb = b[1] - b[0]
    mid = slice(nb // 3, 2 * nb // 3)
    c, mu = per["Ring1B_ctrl"], per["Ring1B_mut"]
    rows.append({"matrix": Path(f).parent.name, "regions": len(m), "bins_per_sample": nb,
                 "upstream": head.get("upstream"), "downstream": head.get("downstream"), "body": head.get("body"),
                 "mean_ctrl": np.nanmean(c), "mean_mut": np.nanmean(mu), "log2_mut_over_ctrl_all_bins": np.log2(np.nanmean(mu) / np.nanmean(c)),
                 "log2_mut_over_ctrl_central_third": np.log2(np.nanmean(mu[:, mid]) / np.nanmean(c[:, mid]))})
R = pd.DataFrame(rows)
R.to_csv(OUT / "challana_matrix_ratios.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 220)
print(R.round(3).to_string(index=False))
