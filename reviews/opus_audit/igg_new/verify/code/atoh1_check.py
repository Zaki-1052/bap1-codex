# research/reviews/opus_audit/igg_new/verify/code/atoh1_check.py
"""Verifier (igg_new/verify): sharpest 500 bp bin in chr6:64,725,000-64,735,000 (Cre-artifact Atoh1 window)
over the +-1 Mb flank density (window excluded), per bp and per non-N bp of the lab hard-masked mm10.
Also the same for two adult ATAC controls and mutants (plotted lab tracks) as reference."""
import numpy as np, pyBigWig, pysam
fa = pysam.FastaFile("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
W = (64725000, 64735000); FL = [(W[0] - 1_000_000, W[0]), (W[1], W[1] + 1_000_000)]
nonN = sum(sum(1 for x in fa.fetch("chr6", a, b) if x not in "Nn") for a, b in FL); tot = sum(b - a for a, b in FL)
print("flank bp", tot, "non-N", nonN)
G = "/data/rs_256/genomewide_plots/"
for n, p in [("IgG1", "/data2/codex/repos/new/igv/IgGnegCtrl1.bw"), ("IgG2", "/data2/codex/repos/new/igv/IgGnegCtrl2.bw"),
             ("ATACctrl1", G + "ATACctrl1.bw"), ("ATACctrl2", G + "ATACctrl2.bw"), ("ATACmut1", G + "ATACmut1.bw"), ("ATACmut2", G + "ATACmut2.bw")]:
    bw = pyBigWig.open(p)
    fs = sum(float(np.nansum(bw.values("chr6", a, b, numpy=True))) for a, b in FL)
    bins = [(a, float(np.nansum(bw.values("chr6", a, a + 500, numpy=True)))) for a in range(W[0], W[1], 500)]
    a, m = max(bins, key=lambda x: x[1])
    print(f"{n}: max 500bp bin at {a}-{a+500} sum {m:.0f}; ratio per bp {m/500/(fs/tot):.1f}; per non-N bp {m/500/(fs/nonN):.1f}")
