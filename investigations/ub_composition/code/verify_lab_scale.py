# research/investigations/ub_composition/code/verify_lab_scale.py
"""Primary check of the delegated normalization trace, from the lab's plotted tracks.

Reads /data/rs_256/genomewide_plots/H2AK119ub{Ctrl,Mut}{1..6}.bw (the lab's percentile-normalized
tracks), sums signal x bp per control-defined class (labels_50bp.npz, classes 0-6 readable), and reports
per collection date: log2(mean mutant total / mean control total) per class on the lab scale, and the
same after dividing each library by its readable total (share/depth-like scale).
"""
import numpy as np
import pandas as pd
import pyBigWig

LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
TRK = "/data/rs_256/genomewide_plots/H2AK119ub{g}{i}.bw"
CHROMS = [f"chr{i}" for i in range(1, 20)]
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
DATES = {1: "2023-09-27", 2: "2024-01-03", 3: "2024-07-25", 4: "2024-07-25", 5: "2025-05-14", 6: "2025-05-14"}
BIN = 50

z = np.load(LAB)
rows = []
for g in ["Ctrl", "Mut"]:
    for i in range(1, 7):
        bw = pyBigWig.open(TRK.format(g=g, i=i))
        sums = np.zeros(8)
        for c in CHROMS:
            lab = z[f"lab_{c}"]
            iv = bw.intervals(c)
            if iv is None:
                continue
            a = np.array(iv, dtype=np.float64)
            s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
            # lab tracks are on a 50 bp grid; merged runs span whole bins (checked)
            last = (e == bw.chroms(c))
            ok = (s % BIN == 0) & ((e % BIN == 0) | last)
            if not ok.all():
                raise RuntimeError(f"{c}: {int((~ok).sum())} intervals off the 50 bp grid")
            nb = (e - s + BIN - 1) // BIN
            bins = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
            vals = np.repeat(v, nb) * np.repeat(np.minimum(BIN, e - s), nb).clip(max=BIN)
            bins = np.minimum(bins, lab.size - 1)
            sums += np.bincount(lab[bins], weights=vals, minlength=8)
        bw.close()
        rows.append({"lib": f"{g}{i}", "genotype": g, "date": DATES[i], **{c: sums[k] for k, c in enumerate(CLASSES)}})
        print(rows[-1]["lib"], flush=True)
D = pd.DataFrame(rows)
D["readable"] = D[CLASSES[:7]].sum(axis=1)
D["quiet"] = D.quiet_inter + D.quiet_genic
D.to_csv("/data2/codex/research/investigations/ub_composition/results/lab_scale_class_sums.tsv", sep="\t", index=False)
out = []
for d, s in D.groupby("date"):
    for c in ["readable", "me3_only", "quiet", "quiet_inter", "quiet_genic", "active", "flank", "ub_other"]:
        lab = np.log2(s[s.genotype == "Mut"][c].mean() / s[s.genotype == "Ctrl"][c].mean())
        sh = np.log2(s[s.genotype == "Mut"].eval(f"{c}/readable")).mean() - np.log2(s[s.genotype == "Ctrl"].eval(f"{c}/readable")).mean()
        out.append({"date": d, "class": c, "lab_scale": lab, "share_scale": sh})
O = pd.DataFrame(out)
O.to_csv("/data2/codex/research/investigations/ub_composition/results/lab_scale_effects.tsv", sep="\t", index=False)
print(O.pivot_table(index="class", columns="date", values=["lab_scale", "share_scale"]).round(3).to_string())
print(O.groupby("class")[["lab_scale", "share_scale"]].mean().round(3).to_string())
