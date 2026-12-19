# research/reviews/opus_audit/code_delegates_1/code/c7_overlap_checks.py
"""Audit check C7: duplicate or overlapping intervals in region sets used without merging
(specific.py peak_universe for K27me3_ctrl.bed and the DiffBind ub consensus; lab_trace region sets),
and how much fragment mass would be double counted in set-level sums."""
import numpy as np, pandas as pd
CH = [f"chr{i}" for i in range(1, 20)]
sets = {
    "K27me3_ctrl (specific me3 universe, lab_trace me3ctrl)": "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27me3_ctrl.bed",
    "220310 late H3K27me3 (lab_trace me3late)": "/data2/rs_256/workdir/DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed",
    "UCSC protein-coding genes (lab_trace pcgenes)": "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed",
}
ub = pd.concat([pd.read_csv(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed", sep="\t", header=None, usecols=[0, 1, 2]) for k in ("up", "down", "invariant")])
for name, p in list(sets.items()) + [("DiffBind up+down+invariant (specific ub universe)", None)]:
    d = ub.copy() if p is None else pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], comment="#")
    d.columns = ["chrom", "start", "end"]
    d = d[d.chrom.isin(CH)]
    nd = len(d) - len(d.drop_duplicates())
    tot_bp, union_bp, n_ov = 0, 0, 0
    for c, g in d.drop_duplicates().groupby("chrom"):
        g = g.sort_values("start")
        s, e = g.start.to_numpy(np.int64), g.end.to_numpy(np.int64)
        tot_bp += int((e - s).sum())
        me = np.maximum.accumulate(e)
        n_ov += int((s[1:] < me[:-1]).sum())
        new = np.concatenate([[True], s[1:] >= me[:-1]])
        gi = np.cumsum(new) - 1
        ms = np.minimum.reduceat(s, np.flatnonzero(new)); mE = np.maximum.reduceat(e, np.flatnonzero(new))
        union_bp += int((mE - ms).sum())
    print(f"{name}: autosomal rows {len(d)}, exact duplicates {nd}, rows overlapping an earlier row {n_ov}, "
          f"summed bp {tot_bp:,}, union bp {union_bp:,}, double-counted bp fraction {(tot_bp - union_bp) / tot_bp:.4f}")
