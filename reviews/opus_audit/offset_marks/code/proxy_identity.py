# research/reviews/opus_audit/offset_marks/code/proxy_identity.py
"""Which replicate track is each single-file 'Ctrl/Mut' proxy (repos/sdsc/bigwigs, peaks/bws, hic/ref_bigwigs)?
For proxies without a byte-identical copy (md5_copies.tsv), compare chr19 50 bp bins with every candidate
replicate track of the same mark: a rescaled or re-rounded copy gives a near-constant per-bin ratio
(median ratio, and the fraction of bins with base >= 1 whose ratio is within 1% of the median) and r ~ 1."""
import glob, sys
import numpy as np, pandas as pd, pyBigWig
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/offset_marks/code")
from audit_sets import binned
R = "/data2/codex/repos/sdsc/bigwigs/"
N = "/media/rs_256/normalization/"
G = "/data/rs_256/genomewide_plots/"
Z = "/data2/rs_256/genomewide_plots/260204_ap_bap1_normalized-control-mutant-late/"
cands = {
    R + "H3K27acMut.bw": sorted(glob.glob(G + "H3K27ac[CM]*[0-9].bw")),
    R + "H3K27me3Ctrl.bw": sorted(glob.glob(G + "H3K27me3[cm]*[0-9].bw")),
    R + "H3K27me3Mut.bw": sorted(glob.glob(G + "H3K27me3[cm]*[0-9].bw")),
    R + "H3K36me3Ctrl.bw": sorted(glob.glob(N + "*H3K36me3*_norm_rnorm.bw")),
    R + "H3K36me3Mut.bw": sorted(glob.glob(N + "*H3K36me3*_norm_rnorm.bw")),
    R + "MeCP2Ctrl.bw": [N + "MeCP2Ctrl.bw", N + "MeCP2Mut.bw"] + sorted(glob.glob(N + "*250917*GST*_norm_rnorm.bw")),
    R + "MeCP2Mut.bw": [N + "MeCP2Ctrl.bw", N + "MeCP2Mut.bw"] + sorted(glob.glob(N + "*250917*GST*_norm_rnorm.bw")),
    "/data2/rs_256/hic/ref_bigwigs/H2AzCtrl.bw": sorted(glob.glob(Z + "sorted_H2AZ_*_late*_rnorm.bw")),
    "/data2/rs_256/hic/ref_bigwigs/H2AzMut.bw": sorted(glob.glob(Z + "sorted_H2AZ_*_late*_rnorm.bw")),
    R + "ATACctrl.bw": sorted(glob.glob(G + "ATAC[cm]*[0-9].bw")),
    R + "ATACmut.bw": sorted(glob.glob(G + "ATAC[cm]*[0-9].bw")),
}
c = "chr19"; rows = []
for proxy, cl in cands.items():
    pb = pyBigWig.open(proxy); n = (pb.chroms(c) + 49) // 50
    x = binned(pb, c, n, proxy).astype(np.float64)
    for q in cl:
        qb = pyBigWig.open(q)
        if qb.chroms(c) != pb.chroms(c):
            continue
        y = binned(qb, c, n, q).astype(np.float64)
        ok = y >= 1
        rat = x[ok] / y[ok]; med = np.median(rat)
        rows.append(dict(proxy=proxy, candidate=q, r=np.corrcoef(np.log1p(x), np.log1p(y))[0, 1], ratio_median=med,
                         frac_within_1pct=np.mean(np.abs(rat / med - 1) < 0.01) if med > 0 else np.nan))
D = pd.DataFrame(rows); D.to_csv(sys.argv[1], sep="\t", index=False)
best = D.sort_values("frac_within_1pct", ascending=False).groupby("proxy").head(2)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(best.sort_values(["proxy", "frac_within_1pct"], ascending=[True, False]).round(4).to_string(index=False))
