# /data2/codex/research/reviews/opus_audit/provenance/code/check_binsums.py
# Validate the numpy binning in atoh1_genomewide_rank.py against pyBigWig exact stats on chr6 and chr19 bins.
import sys, importlib.util, pyBigWig, numpy as np
spec = importlib.util.spec_from_file_location("m", "code/atoh1_genomewide_rank.py")
src = open("code/atoh1_genomewide_rank.py").read().split('print("UTC"')[0]
ns = {}; exec(src, ns)
p = "/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw"
ns["AUTOS"][:] = ["chr6", "chr19"]
R = ns["binsums"](p)
bw = pyBigWig.open(p)
for c in ["chr6", "chr19"]:
    idx = np.r_[0:5, 129450:129470, len(R[c])-3:len(R[c])] if c == "chr6" else np.r_[1000:1010, 50000:50010]
    ex = np.array([bw.stats(c, int(i*500), int(i*500+500), type="sum", exact=True)[0] or 0.0 for i in idx])
    print(c, "max abs diff", np.abs(ex - R[c][idx]).max(), "sum checked", ex.sum())
print("Atoh1 10 kb window sum (expect 34450):", R["chr6"][64725000//500:64735000//500].sum())
