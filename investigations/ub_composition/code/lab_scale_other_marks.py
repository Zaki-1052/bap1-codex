# research/investigations/ub_composition/code/lab_scale_other_marks.py
"""Does the lab's plotted-track scale also offset mutant libraries for H3K27ac, H3K27me3 and ATAC?
Sums signal x bp per control-defined class from /data/rs_256/genomewide_plots/{mark}{ctrl,mut}N.bw and
reports log2(mean mutant / mean control) per class, pooled over all libraries (dates not paired here),
plus the share-scale version (each library divided by its readable total)."""
import numpy as np, pandas as pd, pyBigWig, glob, re
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50
CL = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
z = np.load(LAB)
def class_sums(path):
    bw = pyBigWig.open(path); sums = np.zeros(8)
    for c in CH:
        lab = z[f"lab_{c}"]; iv = bw.intervals(c)
        if iv is None: continue
        a = np.array(iv, dtype=np.float64); s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
        # generic: spread each interval over overlapped 50 bp bins proportionally, vectorized via bin edges
        b0 = s // BIN; b1 = (e - 1) // BIN
        nb = b1 - b0 + 1
        idx = np.repeat(b0, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
        lo = np.maximum(np.repeat(s, nb), idx * BIN); hi = np.minimum(np.repeat(e, nb), (idx + 1) * BIN)
        w = np.repeat(v, nb) * (hi - lo)
        sums += np.bincount(lab[np.minimum(idx, lab.size - 1)], weights=w, minlength=8)
    bw.close(); return sums
rows = []
for mark, pat in [("H3K27ac", "H3K27ac{g}{i}.bw"), ("H3K27me3", "H3K27me3{g}{i}.bw"), ("ATAC", "ATAC{g}{i}.bw")]:
    for f in sorted(glob.glob("/data/rs_256/genomewide_plots/" + pat.replace("{g}", "*").replace("{i}", "[0-9]"))):
        n = f.split("/")[-1]
        g = "mut" if re.search("mut|Mut", n) else "ctrl"
        rows.append({"mark": mark, "lib": n, "genotype": g, **dict(zip(CL, class_sums(f)))})
        print(n, flush=True)
D = pd.DataFrame(rows); D["readable"] = D[CL[:7]].sum(axis=1); D["quiet"] = D.quiet_inter + D.quiet_genic
D.to_csv("results/lab_scale_other_marks_sums.tsv", sep="\t", index=False)
out = []
for mark, s in D.groupby("mark"):
    for c in ["readable", "active", "flank", "ub_other", "quiet", "me3_only"]:
        lab = np.log2(s[s.genotype == "mut"][c].mean() / s[s.genotype == "ctrl"][c].mean())
        sh = np.log2(s[s.genotype == "mut"].eval(f"{c}/readable")).mean() - np.log2(s[s.genotype == "ctrl"].eval(f"{c}/readable")).mean()
        out.append({"mark": mark, "class": c, "lab_scale_pooled": round(lab, 3), "share_scale_pooled": round(sh, 3), "n_mut": int((s.genotype == "mut").sum()), "n_ctrl": int((s.genotype == "ctrl").sum())})
O = pd.DataFrame(out); O.to_csv("results/lab_scale_other_marks.tsv", sep="\t", index=False); print(O.to_string(index=False))
