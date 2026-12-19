# research/reviews/opus_audit/gst_scale/verify/code/v_provenance.py
"""Which adult libraries produced the lab table's Conc_ctrl / Conc_mut? (GS4 provenance, independent counts.)
For each candidate library set, compute log2 of the mean library-size-normalized read count per genotype
(my MAPQ>=30 read counts per window / library MAPQ>=30 autosomal reads, scaled by the set's mean library size)
and compare with the lab's Conc_ctrl / Conc_mut: Pearson r and the spread (MAD) of the difference after removing
its median (a constant offset is expected: reads vs fragments, MAPQ 30 vs 15). Windows with Conc_ctrl and
Conc_mut > 2 only (low counts are dominated by DiffBind's own pseudo-count handling).
Output: verify/results/v_provenance.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"]
ann = pd.read_csv("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3,
                  usecols=["Conc_ctrl", "Conc_mut"])
C = {}; TOT = {}
for t in ad.track:
    w = pd.read_csv(SCR / f"wincov_{t}.tsv", sep="\t", header=None, names=["row", "n"]).set_index("row").n
    C[t] = w; TOT[t] = float(pd.read_csv(SCR / f"wintotal_{t}.tsv", sep="\t", header=None)[1].iloc[0])
C = pd.DataFrame(C)
ann = ann.loc[C.index]
ok = (ann.Conc_ctrl > 2) & (ann.Conc_mut > 2)
cands = {"diffbind14_250724+250917": ad[ad.batch != "260404"], "b250917_10": ad[ad.batch == "250917"],
         "adult16": ad, "b250724_4": ad[ad.batch == "250724"]}
rows = []
for name, s in cands.items():
    mean_tot = np.mean([TOT[t] for t in s.track])
    for g, col in (("ctrl", "Conc_ctrl"), ("mut", "Conc_mut")):
        tr = list(s[s.genotype == g].track)
        x = np.log2((C[tr] / pd.Series({t: TOT[t] for t in tr}) * mean_tot).mean(1) + 1e-9)
        d = (x - ann[col])[ok]
        rows.append(dict(candidate=name, genotype=g, n_windows=int(ok.sum()), pearson=float(np.corrcoef(x[ok], ann[col][ok])[0, 1]),
                         median_offset=float(d.median()), mad_after_offset=float((d - d.median()).abs().median()),
                         frac_within_0p1=float(((d - d.median()).abs() < 0.1).mean())))
R = pd.DataFrame(rows)
R.to_csv(OUT / "v_provenance.tsv", sep="\t", index=False)
print(R.round(4).to_string())
