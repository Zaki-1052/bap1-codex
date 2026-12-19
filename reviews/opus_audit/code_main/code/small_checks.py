# research/reviews/opus_audit/code_main/code/small_checks.py
"""Small checks on ub_composition scripts (outputs only to this folder).
1. map_rna_adjusted.py searches an unsorted end array: are the DiffBind up peaks non-overlapping, so that
   ends sorted by start are monotone? Compare its own-peak flag with the sorted version used in
   map_intergenic_rna_own.py.
2. me3_selection_check.py: how much of each region set (after excluding active/bivalent/unreadable bins)
   lies in bins labelled quiet (classes 0/1), i.e. overlaps the quiet comparator?
3. map_rna_quintiles.tsv: column frac_down_sig is the fraction with padj < 0.05 in either direction.
"""
import numpy as np, pandas as pd
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50
up = pd.read_csv("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
nonmono = 0; overl = 0
for c, u in up.groupby("chrom"):
    u = u.sort_values("s")
    nonmono += int((np.diff(u.e.to_numpy()) < 0).sum()); overl += int((u.s.to_numpy()[1:] < u.e.to_numpy()[:-1]).sum())
print("1. DiffBind up peaks:", len(up), "| ends non-monotone after sorting by start:", nonmono, "| overlapping neighbours:", overl)
G = pd.read_csv("/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv", sep="\t")
G = G[G.in_model & G.log2FoldChange.notna() & G.chrom.isin(CH)].copy()
flags = {}
for name, srt in [("unsorted_ee", False), ("sorted_ee", True)]:
    own = []
    for c, g in G.groupby("chrom"):
        u = up[up.chrom == c].sort_values("s"); ss = u.s.to_numpy(); ee = np.sort(u.e.to_numpy()) if srt else u.e.to_numpy()
        lo = np.searchsorted(ee, g.start.to_numpy() - 5000); hi = np.searchsorted(ss, g.end.to_numpy() + 5000)
        own.append(pd.Series((hi - lo) > 0, index=g.index))
    flags[name] = pd.concat(own)
print("   genes whose own-peak flag differs between versions:", int((flags["unsorted_ee"] != flags["sorted_ee"]).sum()), "of", len(G))
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
lab = {c: z[f"lab_{c}"] for c in CH}
SETS = {
    "ctrl_adult": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_ctrl.bed",
    "mut_adult": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_mut.bed",
    "p12_ctrl": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/P12/P12_K27me3_ctrl.bed",
    "me3late2022": "/data2/rs_256/workdir/DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed",
}
rows = []
for k, f in SETS.items():
    b = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"], comment="#")
    b = b[b.c.isin(CH)]
    cnt = np.zeros(8, dtype=np.int64)
    for c in CH:
        arr = np.zeros(lab[c].size, dtype=bool); d = b[b.c == c]
        for s, e in zip(d.s.to_numpy() // BIN, (d.e.to_numpy() - 1) // BIN + 1):
            arr[s:min(e, arr.size)] = True
        arr &= ~np.isin(lab[c], [4, 5, 7])
        cnt += np.bincount(lab[c][arr], minlength=8)
    tot = cnt.sum()
    rows.append({"set": k, "Mb_after_exclusion": tot * BIN / 1e6, "frac_me3_only": cnt[6] / tot, "frac_quiet": (cnt[0] + cnt[1]) / tot,
                 "frac_flank": cnt[2] / tot, "frac_ub_other": cnt[3] / tot, "Mb_quiet": (cnt[0] + cnt[1]) * BIN / 1e6})
R = pd.DataFrame(rows); R.to_csv("results/me3_set_composition.tsv", sep="\t", index=False)
print("2. region-set composition by control label:\n", R.round(4).to_string(index=False))
Q = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/map_rna_quintiles.tsv", sep="\t")
print("3. map_rna_quintiles:\n", Q.round(4).to_string(index=False))
