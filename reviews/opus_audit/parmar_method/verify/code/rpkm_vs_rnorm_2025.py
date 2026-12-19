# research/reviews/opus_audit/parmar_method/verify/code/rpkm_vs_rnorm_2025.py
# Attribution check for PM2 on the one collection date whose inputs entered the lab's last percentile
# run as plain bamCoverage RPKM tracks (2025-05-14; lab_trace README). Compares the mutant/control
# log2 ratio of total signal over chr1-19 (all bins and readable bins) in the RPKM input tracks
# (/media/rs_256/normalization/H2AK119ub{lib}.bw) with the same ratio in the plotted percentile tracks.
# If the RPKM ratio is ~0 and the percentile ratio is ~-0.2, the percentile step creates the offset.
# Also recomputes the lab rule's 99th percentile on the four RPKM inputs (union-nonzero bins over the
# 12 inputs would be needed for an exact nf; here per-track nonzero bins, chr1-19+X, mask removed).
# Usage: python -I rpkm_vs_rnorm_2025.py
import numpy as np, pandas as pd, pyBigWig, time

BIN = 50
LIBS = ["Ctrl5", "Ctrl6", "Mut5", "Mut6"]
SRC = {"rpkm_input": "/media/rs_256/normalization/H2AK119ub{}.bw", "percentile": "/data/rs_256/genomewide_plots/H2AK119ub{}.bw"}
labels = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
mask = pd.read_csv("/data2/codex/repos/mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed",
                   sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
AUT = [f"chr{i}" for i in range(1, 20)]


def bins(bw, chrom, size):
    arr = np.zeros((size + BIN - 1) // BIN)
    for s, e, v in bw.intervals(chrom) or []:
        arr[s // BIN:(e + BIN - 1) // BIN] = v
    return arr


print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
rows = []
for kind, pat in SRC.items():
    for lib in LIBS:
        bw = pyBigWig.open(pat.format(lib))
        T_all = T_read = 0.0
        nz = []
        for chrom in AUT + ["chrX"]:
            a = bins(bw, chrom, bw.chroms()[chrom])
            if chrom in AUT:
                lab = labels[f"lab_{chrom}"][:len(a)]
                T_all += a.sum() * BIN
                T_read += a[:len(lab)][lab != 7].sum() * BIN
            keep = np.ones(len(a), bool)
            for _, m in mask[mask.chrom == chrom].iterrows():
                keep[m.start // BIN:(m.end + BIN - 1) // BIN] = False
            x = a[keep]
            nz.append(x[x > 0])
        rows.append(dict(kind=kind, lib=lib, T_all=T_all, T_readable=T_read, p99_nonzero=float(np.quantile(np.concatenate(nz), 0.99))))
        bw.close()
df = pd.DataFrame(rows)
print(df.to_string(index=False))
for kind in SRC:
    d = df[df.kind == kind].set_index("lib")
    for col in ["T_all", "T_readable"]:
        r = np.mean(np.log2(d.loc[["Mut5", "Mut6"], col])) - np.mean(np.log2(d.loc[["Ctrl5", "Ctrl6"], col]))
        print(f"{kind} {col}: log2 mean(mut)/mean(ctrl) (geometric) = {r:+.4f}")
d_in = df[df.kind == "rpkm_input"].set_index("lib"); d_pc = df[df.kind == "percentile"].set_index("lib")
print("percentile/input total ratio per lib:", (d_pc.T_readable / d_in.T_readable).round(4).to_dict())
