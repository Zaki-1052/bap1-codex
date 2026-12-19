# research/reviews/opus_audit/offset_marks/code/mask_sensitivity.py
"""Why does the adult H3K27ac date-paired offset differ by ~0.003 from Opus (+0.152 here, +0.155 in
ub_composition/results/p99_other_marks_offsets.tsv)? Recompute totals with Opus's readable definition
(labels_50bp.npz lab < 7: >=50% non-N and not an assembly gap, padded with False beyond the label array)
next to ours (>= 25 non-N bases), for the adult H3K27ac and H2AK119ub plotted tracks."""
import sys
import numpy as np, pandas as pd, pyBigWig
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/offset_marks/code")
from audit_sets import binned, BIN
S = pd.read_csv("results/sets.tsv", sep="\t", dtype=str).fillna("")
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
r = np.load("/data2/codex/work/scratch/opus_audit/offset_marks/readable_50bp.npz")
rows = []
for sid in ["adult_ac", "adult_ub"]:
    for _, t in S[S.set_id == sid].iterrows():
        bw = pyBigWig.open(t.path); a = b = 0.0
        for c in [f"chr{i}" for i in range(1, 20)]:
            L = bw.chroms(c); n = (L + BIN - 1) // BIN
            v = binned(bw, c, n, t.path).astype(np.float64)
            lab = z[f"lab_{c}"]; rd_opus = np.zeros(n, bool); rd_opus[:min(n, lab.size)] = lab[:n] < 7
            a += v[rd_opus].sum() * BIN; b += v[r[c] >= 25].sum() * BIN
        rows.append(dict(set_id=sid, track=t.track, condition=t.condition, batch=t.batch, T_opus_label=a, T_nonN25=b))
D = pd.DataFrame(rows); D.to_csv("results/mask_sensitivity.tsv", sep="\t", index=False)
for (sid, bt), s in D.groupby(["set_id", "batch"]):
    f = lambda k: np.log2(s[s.condition == "mut"][k].mean() / s[s.condition == "ctrl"][k].mean())
    print(sid, bt, round(f("T_opus_label"), 4), round(f("T_nonN25"), 4))
