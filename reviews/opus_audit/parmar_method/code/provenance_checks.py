# research/reviews/opus_audit/parmar_method/code/provenance_checks.py
"""Saved versions of the provenance checks quoted in README.md.

1. Parmar S3 '3D' / 'S5B' / '3B late' coordinates vs the lab late H3K27me3 BEDs
   (BED start + 1 convention).
2. 3D vs S5B: same p-values? same fold-change definition? 3D adj.P vs S5B adj.P
   on shared rows (tests whether BH ran over 15,809 rows).
3. Parmar S2 blacklist vs the code's manual.mask.ultimate.bed.
4. computeMatrix headers of lab matrices (sample labels, mode, body, flags).
5. Chromosome tabulation of kept/dropped rows in this unit's region sums.

Usage: python provenance_checks.py <scratch_dir_with_supplement> <unit_dir>
"""
import glob
import gzip
import json
import sys

import bioframe as bf
import numpy as np
import pandas as pd

S, D = sys.argv[1], sys.argv[2]
s3 = pd.ExcelFile(f"{S}/download_supp/pgen.1011843.s003")
d3 = pd.read_excel(s3, "3D")
s5 = pd.read_excel(s3, "S5B")
b3 = pd.read_excel(s3, "3B late peak regions")
b3e = pd.read_excel(s3, "3B early peak regions")

print("== 1. S3 coordinates vs lab BEDs (key = chrom:start+off-end)")
beds = {
    "220310index29H3K27me3LatePeakRegions.bed": "/data2/rs_256/hic/cool/mariner_hi-c/peaks/old/other/220310index29H3K27me3LatePeakRegions.bed",
    "220310index29H3K27me3LatePeakRegions_subtracted.bed": "/data2/rs_256/workdir/DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed",
}
for name, path in beds.items():
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2])
    for off in (0, 1):
        k = set(b[0] + ":" + (b[1] + off).astype(str) + "-" + b[2].astype(str))
        for lab, df in (("3D", d3), ("S5B", s5), ("3B late", b3), ("3B early", b3e)):
            c = set(df.iloc[:, 0])
            print(f"{name}\tstart+{off}\t{lab}\tn_sheet={len(c)}\tn_bed={len(k)}\tshared={len(c & k)}")
print("3B late and 3D rows identical in order:", bool((b3.iloc[:, 0].values == d3.iloc[:, 0].values).all()))

print("\n== 2. 3D vs S5B")
m = d3.merge(s5, on="Coordinate", suffixes=("_3D", "_S5B"))
print("rows 3D", len(d3), "S5B", len(s5), "shared", len(m))
print("corr log10 adj.P:", np.corrcoef(np.log10(m["adj.P.Val_3D"]), np.log10(m["adj.P.Val_S5B"]))[0, 1])
dp = (m["adj.P.Val_3D"] - m["adj.P.Val_S5B"]).abs()
print("max |adj.P 3D - adj.P S5B| on shared rows:", dp.max(), "; rows exactly equal:", int((dp == 0).sum()))
x = b3.iloc[:, 1:].astype(float).values
fc_ratio = np.log2(x[:, 4:].mean(1) / x[:, :4].mean(1))
with np.errstate(divide="ignore"):
    lx = np.log2(x)
lx[~np.isfinite(lx)] = np.nan
fc_meanlog = np.nanmean(lx[:, 4:], 1) - np.nanmean(lx[:, :4], 1)
mm = pd.DataFrame({"Coordinate": b3.iloc[:, 0], "fc_ratio": fc_ratio, "fc_meanlog": fc_meanlog}).merge(s5, on="Coordinate")
print("3D log2 FC == log2 ratio of means: max abs diff", np.abs(fc_ratio - d3["log2 FC"].values).max())
print("S5B logFC vs mean-of-log2 difference (limma coefficient): max abs diff", np.nanmax(np.abs(mm.fc_meanlog - mm.logFC)))
print("S5B logFC - 3D log2 FC: median", np.median(m["logFC"] - m["log2 FC"]), "max abs", np.abs(m["logFC"] - m["log2 FC"]).max())
for nm, df, fc, p in (("3D", d3, "log2 FC", "adj.P.Val"), ("S5B", s5, "logFC", "adj.P.Val")):
    sig = df[p] < 0.05
    print(nm, "n", len(df), "down", int((sig & (df[fc] < 0)).sum()), "up", int((sig & (df[fc] > 0)).sum()),
          "down1.5x", int((sig & (df[fc] <= -np.log2(1.5))).sum()), "up1.5x", int((sig & (df[fc] >= np.log2(1.5))).sum()))

print("\n== 3. Parmar S2 blacklist vs code mask")
s2 = pd.read_excel(f"{S}/download_supp/pgen.1011843.s002", header=None)
s2.columns = ["chrom", "start", "end"]
mask = pd.read_csv("/media/rs_256/normalization/master_files/manual.mask.ultimate.bed", sep="\t", header=None).iloc[:, :3]
mask.columns = ["chrom", "start", "end"]
print("S2 rows", len(s2), "bp", int((s2.end - s2.start).sum()), "| mask rows", len(mask), "bp", int((mask.end - mask.start).sum()))
cov = bf.coverage(s2, mask)
exact = s2.merge(mask, on=["chrom", "start", "end"])
print("mask intervals identical to an S2 row:", len(exact), "of", len(mask))
nm_ = cov[cov.coverage == 0]
main = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
sub = nm_[nm_.chrom.isin(main)]
print("S2 rows with no mask overlap:", len(nm_), "; on chr1-19/X:", len(sub), "bp", int((sub.end - sub.start).sum()))

print("\n== 4. computeMatrix headers of lab matrices")
pats = ["/data/rs_256/genomewide_plots/*h2ak119ub*/matrix_*.gz", "/data/rs_256/genomewide_plots/heatmap_outputs/matrix_*h2ak119ub*.gz",
        "/data2/rs_256/genomewide_plots/matrix_addison_bap1_h2*.gz", "/data2/rs_256/genomewide_plots/260417_ap_h2az_genotype_quant_upreg/matrix_*.gz"]
for pat in pats:
    for f in sorted(glob.glob(pat)):
        with gzip.open(f, "rt") as fh:
            h = json.loads(fh.readline()[1:])
        mode = "scale-regions" if h["body"][0] > 0 else f"reference-point({h['ref point'][0]})"
        print(f"{f}\t{mode}\tbody={h['body'][0]}\tup={h['upstream'][0]}\tdown={h['downstream'][0]}\tbin={h['bin size'][0]}\t"
              f"mdz={h['missing data as zero']}\tskipz={h['skip zeros']}\tn_regions={h['group_boundaries'][-1]}\tsamples={','.join(h['sample_labels'])}")

print("\n== 5. Chromosome tabulation of kept rows")
for lab, bed in (("me3late", beds["220310index29H3K27me3LatePeakRegions.bed"]), ("pcgenes", "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed")):
    b = pd.read_csv(bed, sep="\t", header=None, usecols=[0, 1, 2])
    k = pd.read_csv(f"{D}/results/{lab}_parmar_sums.tsv.gz", sep="\t", usecols=[0, 1, 2])
    cls = lambda c: np.where(c.isin([f"chr{i}" for i in range(1, 20)]), "autosome", np.where(c.isin(["chrX", "chrY", "chrM"]), c, "other contig"))
    t = pd.DataFrame({"in_bed": pd.Series(cls(b[0])).value_counts(), "kept": pd.Series(cls(k["chrom"])).value_counts()}).fillna(0).astype(int)
    print(lab); print(t.to_string())
