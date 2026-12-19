# research/investigations/ub_composition/code/me3_selection_check.py
"""Does the adult H3K27me3 domain loss survive region sets not called from the compared control libraries?
Region sets (each minus control active classes, i.e. bins labelled active or bivalent are excluded):
  ctrl_adult  : K27me3_ctrl.bed (adult consensus control; likely called from these control libraries)
  mut_adult   : K27me3_mut.bed (mirror: called from the mutant libraries; selection bias would favour mutants)
  p12_ctrl    : P12 control consensus H3K27me3 peaks (different animals)
  me3late2022 : 220310index29H3K27me3LatePeakRegions_subtracted.bed (2022 experiment)
Quiet reference = label classes quiet_inter + quiet_genic (control-defined, >=5 kb from any control peak).
Per collection date: log2 mutant/control share in region set minus same for quiet.
Fragments: adult H3K27me3 realigned by the other_assays agent (code/align_me3.py there), retained in work/retained/opus/fragments_me3_adult/.
"""
import numpy as np, pandas as pd, pyarrow.parquet as pq
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
lab = {c: z[f"lab_{c}"] for c in CH}
SETS = {
    "ctrl_adult": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_ctrl.bed",
    "mut_adult": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_mut.bed",
    "p12_ctrl": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/P12/P12_K27me3_ctrl.bed",
    "me3late2022": "/data2/rs_256/workdir/DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed",
}
masks = {}
for k, f in SETS.items():
    b = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"], comment="#")
    b = b[b.c.isin(CH)]
    m = {}
    for c in CH:
        arr = np.zeros(lab[c].size, dtype=bool); d = b[b.c == c]
        for s, e in zip(d.s.to_numpy() // BIN, (d.e.to_numpy() - 1) // BIN + 1):
            arr[s:min(e, arr.size)] = True
        arr &= ~np.isin(lab[c], [4, 5, 7])   # drop control active/bivalent and unreadable bins
        m[c] = arr
    masks[k] = m
    print(k, len(b), "intervals;", sum(int(v.sum()) for v in m.values()) * BIN / 1e6, "Mb after excluding active/bivalent", flush=True)
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
META = META[META.public_name.str.startswith("H3K27me3Late")]
rows = []
for _, r in META.iterrows():
    t = pq.read_table(f"/data2/codex/work/retained/opus/fragments_me3_adult/{r.run_accession}.parquet").to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    cnt = {k: 0 for k in SETS}; quiet = 0; readable = 0
    for ch, s in t.groupby("ch"):
        c = f"chr{int(ch)}"
        b = np.minimum((s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2) // BIN, lab[c].size - 1)
        L = lab[c][b]; readable += int((L < 7).sum()); quiet += int(((L == 0) | (L == 1)).sum())
        for k in SETS:
            cnt[k] += int(masks[k][c][b].sum())
    rows.append({"name": r.public_name, "date": r.collection_date, "genotype": "mut" if "Mut" in r.public_name else "ctrl",
                 "readable": readable, "quiet": quiet, **cnt})
    print(r.public_name, flush=True)
D = pd.DataFrame(rows); D.to_csv("/data2/codex/research/investigations/ub_composition/results/me3_selection_counts.tsv", sep="\t", index=False)
out = []
for d, s in D.groupby("date"):
    for k in SETS:
        sh = lambda g, col: np.log2(s[s.genotype == g][col] / s[s.genotype == g].readable).mean()
        dom = sh("mut", k) - sh("ctrl", k); q = sh("mut", "quiet") - sh("ctrl", "quiet")
        out.append({"date": d, "set": k, "domain": dom, "quiet": q, "domain_minus_quiet": dom - q})
O = pd.DataFrame(out); O.to_csv("/data2/codex/research/investigations/ub_composition/results/me3_selection_check.tsv", sep="\t", index=False)
print(O.pivot_table(index="set", columns="date", values="domain_minus_quiet").round(3).to_string())
print(O.groupby("set")[["domain", "quiet", "domain_minus_quiet"]].mean().round(3).to_string())
