# research/reviews/opus_audit/genotype_sweep_chromatin/identity_corr.py
"""Second identity check for the early H2A.Z family: Spearman correlation of chr19 5 kb bin
fragment counts (read 1, MAPQ>=30) of each early library with the leave-one-out mean profile
of each labelled mark (H2AZ, H2AZac, H2AZub), excluding the two suspect libraries from the
centroids."""
import time
from pathlib import Path
import numpy as np, pandas as pd, pysam
from scipy.stats import spearmanr
OUT = Path(__file__).resolve().parent
SUSPECT = {"H2AZac_early_mut3", "H2AZub_early_mut2"}
lib = pd.read_csv(OUT / "libraries.tsv", sep="\t")
lib = lib[(lib.source == "bam") & lib.mark.str.startswith("H2AZ") & (lib.stage == "P12_early")]
prof = {}
for r in lib.itertuples():
    v = np.zeros(61_431_566 // 5000 + 1)
    for a in pysam.AlignmentFile(r.path).fetch("chr19"):
        if a.flag & 3844 or a.mapping_quality < 30 or not a.is_read1 or not a.is_proper_pair:
            continue
        tl = abs(a.template_length)
        if 0 < tl <= 2000:
            v[(min(a.reference_start, a.next_reference_start) + tl // 2) // 5000] += 1
    prof[r.library] = v / v.sum()
marks = dict(zip(lib.library, lib.mark))
rows = []
for L, v in prof.items():
    row = {"library": L, "label_mark": marks[L]}
    for m in ["H2AZ", "H2AZac", "H2AZub"]:
        cen = np.mean([prof[x] for x in prof if marks[x] == m and x != L and x not in SUSPECT], axis=0)
        row[f"rho_{m}"] = spearmanr(v, cen).statistic
    row["best"] = max(["H2AZ", "H2AZac", "H2AZub"], key=lambda m: row[f"rho_{m}"])
    rows.append(row)
df = pd.DataFrame(rows)
df.to_csv(OUT / "identity_corr.tsv", sep="\t", index=False, float_format="%.4f")
print(time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()))
print(df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
