# research/reviews/opus_audit/chromhmm/code/state_context.py
"""Context checks on the four 251230 ChromHMM state BEDs (audit unit "chromhmm").

1. Source test: wild-type (Parmar et al. 2025, C57BL/6J P94) peaks absent from the Bap1 adult
   control consensus, versus Bap1 adult control peaks absent from the wild-type set. A model
   trained on the wild-type libraries should place the former in the matching state at least
   as often as the latter.
2. Correspondence with the Hi-C project's own ChromHMM models (12-state 5-mark; 15/18-state
   9-mark), which were trained on a mix of Parmar wild-type peaks, Bap1 control peaks and
   P12 H3K9me3. Reports, for every 251230 state, the share of its bins in each Hi-C model state.
3. Promoter location: share of state bins and segments within +-1 kb of a GENCODE vM25 gene TSS
   (protein-coding genes and all genes).
4. Spacing of segments, which matters for deepTools reference-point heatmaps (+-5 kb around
   each segment centre): share of segment centres with another centre of the same state
   within 5 kb, and the number of distinct 10 kb windows after merging.
Outputs to ../results/. Inputs are read-only.
"""
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import state_overlap as so  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else "results"
HIC = "/data2/rs_256/hic/cool/mariner_hi-c/cluster/outputs/bap1_late"
HIC_MODELS = {
    "hic12_5mark": (f"{HIC}/chromHMM/learned_model/cerebellum_late_12_dense.bed", f"{HIC}/chromHMM/12state_rename_cerebellum.txt"),
    "hic15_9mark_intersect": (f"{HIC}/chromHMM_9mark_intersect/learned_model_15/cerebellum_late_15_dense.bed", f"{HIC}/chromHMM_9mark_intersect/15state_rename_cerebellum.txt"),
    "hic18_9mark_intersect": (f"{HIC}/chromHMM_9mark_intersect/learned_model_18/cerebellum_late_18_dense.bed", f"{HIC}/chromHMM_9mark_intersect/18state_rename_cerebellum.txt"),
}
GTF = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"


def state_frames():
    out = {}
    for sname, fn in so.STATES.items():
        df = so.read_bed(os.path.join(so.STATE_DIR, fn), keep_name=True)
        out[sname] = df[df.chrom.isin(so.CHROMS)].reset_index(drop=True)
    return out


def source_test(sizes, smasks):
    gb = sum(sizes[c] // so.BIN + 1 for c in so.CHROMS)
    pairs = [("H3K27ac", "WT_P94_H3K27ac(Late2)", "Bap1ad_ctrl_H3K27ac"),
             ("H3K27me3", "WT_P94_H3K27me3(Late1)", "Bap1ad_ctrl_H3K27me3"),
             ("H3K4me3", "WT_P94_H3K4me3(Late2)", "Bap1ad_ctrl_H3K4me3")]
    rows = []
    for mark, wt, bc in pairs:
        a = so.read_bed(so.PEAKSETS[wt]); b = so.read_bed(so.PEAKSETS[bc])
        a = a[a.chrom.isin(so.CHROMS)]; b = b[b.chrom.isin(so.CHROMS)]
        for label, sub in [(f"WTonly_vs_Bap1ctrl_{mark}", so.only(a, b)), (f"Bap1ctrlonly_vs_WT_{mark}", so.only(b, a))]:
            pm = so.bin_mask(sub, sizes)
            pb = sum(pm[c].sum() for c in so.CHROMS)
            for sname, sm in smasks.items():
                sb = sum(sm[c].sum() for c in so.CHROMS)
                both = sum((sm[c] & pm[c]).sum() for c in so.CHROMS)
                rows.append(dict(peakset=label, state=sname, n_peaks=len(sub), peak_bins=int(pb), both_bins=int(both),
                                 p_state=both / sb, fold=(both / sb) / (pb / gb), share_of_peakbins=both / pb,
                                 peaks_hit=so.interval_hits(sub, sm), frac_peaks_hit=so.interval_hits(sub, sm) / len(sub)))
    return pd.DataFrame(rows)


def hic_correspondence(sizes, smasks):
    rows = []
    for model, (dense, rename) in HIC_MODELS.items():
        names = pd.read_csv(rename, sep="\t", header=None, names=["E", "name"])
        names["state"] = names.E.str.replace("E", "").astype(int)
        nm = names.set_index("state")["name"].to_dict()
        d = pd.read_csv(dense, sep="\t", header=None, skiprows=1, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "st"])
        d = d[d.chrom.isin(so.CHROMS)]
        lab = {c: np.zeros(sizes[c] // so.BIN + 1, dtype=np.int16) for c in so.CHROMS}
        for c, s, e, st in d.itertuples(index=False):
            lab[c][s // so.BIN:(e - 1) // so.BIN + 1] = st
        for sname, sm in smasks.items():
            vals = np.concatenate([lab[c][sm[c]] for c in so.CHROMS])
            tot = len(vals)
            u, n = np.unique(vals, return_counts=True)
            for st, k in sorted(zip(u, n), key=lambda x: -x[1]):
                rows.append(dict(model=model, state_251230=sname, hic_state=int(st), hic_name=nm.get(int(st), "unassigned" if st == 0 else "?"),
                                 bins=int(k), share=k / tot))
    return pd.DataFrame(rows)


def tss_table():
    rows = []
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene" or f[0] not in so.CHROMS:
                continue
            gt = re.search(r'gene_type "([^"]+)"', f[8]).group(1)
            tss = int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1
            rows.append((f[0], tss, gt))
    return pd.DataFrame(rows, columns=["chrom", "tss", "gene_type"])


def tss_location(sizes, smasks, sframes):
    t = tss_table()
    rows = []
    for label, sub in [("protein_coding", t[t.gene_type == "protein_coding"]), ("all_genes", t)]:
        win = pd.DataFrame(dict(chrom=sub.chrom, start=(sub.tss - 1000).clip(lower=0), end=sub.tss + 1001, name=""))
        wm = so.bin_mask(win, sizes)
        gb = sum(sizes[c] // so.BIN + 1 for c in so.CHROMS)
        wb = sum(wm[c].sum() for c in so.CHROMS)
        for sname, sm in smasks.items():
            sb = sum(sm[c].sum() for c in so.CHROMS)
            both = sum((sm[c] & wm[c]).sum() for c in so.CHROMS)
            seg = sframes[sname]
            rows.append(dict(tss_set=label, n_tss=len(sub), state=sname, share_state_bins_within_1kb=both / sb,
                             genome_share_within_1kb=wb / gb, fold=(both / sb) / (wb / gb),
                             segments=len(seg), segments_within_1kb=so.interval_hits(seg, wm),
                             share_segments_within_1kb=so.interval_hits(seg, wm) / len(seg)))
    return pd.DataFrame(rows)


def spacing(sframes):
    rows = []
    for sname, df in sframes.items():
        near, merged = 0, 0
        for c in so.CHROMS:
            cen = np.sort(((df[df.chrom == c].start + df[df.chrom == c].end) // 2).values)
            if len(cen) == 0:
                continue
            gaps = np.diff(cen)
            nn = np.full(len(cen), np.inf)
            nn[1:] = np.minimum(nn[1:], gaps)
            nn[:-1] = np.minimum(nn[:-1], gaps)
            near += int((nn <= 5000).sum())
            # merge +-5 kb windows
            merged += 1 + int((gaps > 10000).sum())
        rows.append(dict(state=sname, segments=len(df), centres_with_neighbour_within_5kb=near,
                         share_with_neighbour_within_5kb=near / len(df), distinct_merged_10kb_windows=merged,
                         median_segment_bp=float((df.end - df.start).median()),
                         share_segments_200_to_600bp=float(((df.end - df.start) <= 600).mean())))
    return pd.DataFrame(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    sizes = so.chrom_sizes("/data2/rs_256/hic/cool/mariner_hi-c/peaks/mm10.chrom.sizes")
    sframes = state_frames()
    smasks = {k: so.bin_mask(v, sizes) for k, v in sframes.items()}
    so.log("source test")
    source_test(sizes, smasks).to_csv(os.path.join(OUT, "source_wt_vs_bap1ctrl.tsv"), sep="\t", index=False, float_format="%.5g")
    so.log("hic correspondence")
    hic_correspondence(sizes, smasks).to_csv(os.path.join(OUT, "hic_model_correspondence.tsv"), sep="\t", index=False, float_format="%.5g")
    so.log("tss")
    tss_location(sizes, smasks, sframes).to_csv(os.path.join(OUT, "tss_location.tsv"), sep="\t", index=False, float_format="%.5g")
    so.log("spacing")
    spacing(sframes).to_csv(os.path.join(OUT, "segment_spacing.tsv"), sep="\t", index=False, float_format="%.5g")
    so.log("done")


if __name__ == "__main__":
    main()
