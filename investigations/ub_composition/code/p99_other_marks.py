# research/investigations/ub_composition/code/p99_other_marks.py
"""Were the plotted H3K27ac, H3K27me3 and ATAC tracks made with the same percentile rule as H2AK119ub?
Lab rule (backup_backupnormalization.r): 50 bp bins on chr1-19+X, drop bins zero in all libraries of the set,
drop the manual mask, 99th percentile per library. Equal p99 across a mark's tracks indicates the rule was
applied. Also reports date-paired mutant/control total-signal offsets (readable autosomes, label array).
Audit fixes (December 19, 2026, reviews/opus_audit/rederive_offsets_background, code_main): totals are now
summed in float64 (float32 row sums shifted H3K27ac offsets by up to 0.005 log2), and plotted H3K27me3 tracks
1 and 2 are mapped to public libraries 2 and 1 (both genotypes; verified by chr19 profiles), which corrects
two date labels. Earlier outputs: results/superseded/p99_other_marks*.float32_swapped.tsv."""
import glob, re
import numpy as np, pandas as pd, pyBigWig
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
BIN = 50
MASK = "/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str).set_index("public_name")
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")

def binned(bw, c, n):
    out = np.zeros(n, dtype=np.float32)
    iv = bw.intervals(c)
    if iv is None:
        return out
    a = np.array(iv, dtype=np.float64); s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    nb = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    out[np.minimum(idx, n - 1)] = np.repeat(v, nb)
    return out

mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
rows, tot = [], []
for mark, pat, pub in [("H2AK119ub", "H2AK119ub{g}{i}.bw", "H2AK119ubLate{G}{i}"), ("H3K27ac", "H3K27ac{g}{i}.bw", "H3K27acLate{G}{i}"),
                       ("H3K27me3", "H3K27me3{g}{i}.bw", "H3K27me3Late{G}{i}"), ("ATAC", "ATAC{g}{i}.bw", "ATAC{g}{i}")]:
    files = []
    for g in (["Ctrl", "Mut"] if mark in ("H2AK119ub", "H3K27ac") else ["ctrl", "mut"]):
        for f in sorted(glob.glob(f"/data/rs_256/genomewide_plots/{pat.format(g=g, i='[0-9]')}")):
            i = re.search(r"(\d+)\.bw$", f).group(1)
            if mark == "H3K27me3":
                i = {"1": "2", "2": "1"}.get(i, i)  # plotted track 1/2 = public library 2/1
            G = "Ctrl" if g.lower() == "ctrl" else "Mut"
            name = pub.format(G=G, g=g, i=i)
            files.append((f, "ctrl" if g.lower() == "ctrl" else "mut", META.loc[name, "collection_date"] if name in META.index else "NA", name))
    bws = [pyBigWig.open(f) for f, *_ in files]
    vals = {k: [] for k in range(len(files))}
    tots = np.zeros(len(files))
    for c in CH:
        n = bws[0].chroms(c) // BIN + 1
        M = np.vstack([binned(b, c, n) for b in bws])
        keep = M.max(axis=0) > 0
        mm = mask[mask.c == c]
        for s, e in zip(mm.s, mm.e):
            keep[s // BIN:(e - 1) // BIN + 1] = False
        for k in range(len(files)):
            vals[k].append(M[k, keep])
        if c != "chrX":
            lab = z[f"lab_{c}"]
            rd = lab[:n] < 7 if lab.size >= n else np.r_[lab < 7, np.zeros(n - lab.size, bool)]
            tots += M[:, :rd.size][:, rd].astype(np.float64).sum(axis=1) * BIN
    for k, (f, g, d, name) in enumerate(files):
        rows.append({"mark": mark, "track": f.split("/")[-1], "public_name": name, "genotype": g, "date": d,
                     "p99_labbins": float(np.quantile(np.concatenate(vals[k]), 0.99)), "readable_total": tots[k]})
    print(mark, "done", flush=True)
D = pd.DataFrame(rows)
D.to_csv("/data2/codex/research/investigations/ub_composition/results/p99_other_marks.tsv", sep="\t", index=False)
print(D.groupby("mark").p99_labbins.agg(["min", "max", "std"]).round(4))
off = []
for (mark, d), s in D.groupby(["mark", "date"]):
    if set(s.genotype) != {"ctrl", "mut"}:
        continue
    off.append({"mark": mark, "date": d, "offset": np.log2(s[s.genotype == "mut"].readable_total.mean() / s[s.genotype == "ctrl"].readable_total.mean())})
O = pd.DataFrame(off)
O.to_csv("/data2/codex/research/investigations/ub_composition/results/p99_other_marks_offsets.tsv", sep="\t", index=False)
print(O.round(3).to_string(index=False))
print(O.groupby("mark").offset.agg(["mean", "min", "max", "count"]).round(3))
