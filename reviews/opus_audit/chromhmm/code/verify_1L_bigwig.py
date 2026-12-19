# research/reviews/opus_audit/chromhmm/code/verify_1L_bigwig.py
"""Independent route for panel 1L: sum H2AK119ub signal over state-3 segments straight from the lab bigWigs
(pyBigWig exact stats, autosomes, no readable-bin mask), normalise by the p99_other_marks readable totals,
and compare lab vs depth log2 mut/ctrl with state_genotype_scale.py (h5 repacks, readable bins only)."""
import numpy as np, pandas as pd, pyBigWig
S = pd.read_csv("/data/rs_256/genomewide_plots/251230-Challana-EmissionState3-bivalent.bed", sep="\t", header=None, usecols=[0, 1, 2])
S = S[S[0].isin([f"chr{i}" for i in range(1, 20)])]
T = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/p99_other_marks.tsv", sep="\t").set_index("track")
rows = []
for g in ["Ctrl", "Mut"]:
    for i in range(1, 7):
        f = f"H2AK119ub{g}{i}.bw"
        bw = pyBigWig.open(f"/data/rs_256/genomewide_plots/{f}")
        tot = 0.0
        for c, s, e in S.itertuples(index=False):
            v = bw.stats(c, int(s), int(e), type="mean", exact=True)[0]
            tot += (v or 0.0) * (e - s)
        bw.close()
        rows.append(dict(track=f, genotype=g, s3=tot, readable_total=T.loc[f, "readable_total"]))
D = pd.DataFrame(rows)
c, m = D[D.genotype == "Ctrl"], D[D.genotype == "Mut"]
print(D.to_string())
print("lab", np.log2(m.s3.mean() / c.s3.mean()), "depth", np.log2((m.s3 / m.readable_total).mean() / (c.s3 / c.readable_total).mean()))
