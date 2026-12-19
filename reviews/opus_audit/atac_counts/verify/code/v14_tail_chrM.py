# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v14_tail_chrM.py
# AC2 follow-ups.
# (a) The lab Fold is DESeq2 log2FC after DiffBind's shrinkage step (lfcShrink, shrink=TRUE). Shrinkage
#     pulls Fold toward zero, so centring at the shrunk median (+0.086) under-corrects a global offset.
#     Re-centre at the composition offsets found on unshrunk scales (0.12-0.19) and recount tails.
# (b) Is the genotype offset driven by chrM? Within-date Spearman(offset, chrM share) and the
#     mutant-minus-control mean of log2(1 - chrM share), i.e. how much a library-size denominator that
#     includes chrM could shift mutants relative to controls.
# (c) Confidence interval for the pooled and per-date mutant-minus-control offset (Welch).
import numpy as np, pandas as pd
from scipy import stats
V = "/data2/codex/research/reviews/opus_audit/atac_counts/verify"
FULL = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
lab = pd.read_csv(FULL, sep="\t", usecols=["Fold", "FDR"])
f = lab.Fold.to_numpy()
print("(a) lab Fold (shrunk): median", round(np.median(f), 4))
for c in [0.0, 0.086, 0.12, 0.16, 0.18]:
    g = f - c
    parts = []
    for t in (0.5, 1.0, 1.5):
        u, d = int((g > t).sum()), int((g < -t).sum())
        parts.append(f"|x|>{t}: {u}/{d} up share {u/(u+d):.3f}")
    s = lab.FDR.to_numpy() < 0.05
    us, ds = int((s & (g > 1)).sum()), int((s & (g < -1)).sum())
    print(f"  centre {c:+.3f}: " + "; ".join(parts) + f"; FDR<0.05 & |x|>1: {us}/{ds} ({us/(us+ds):.3f})")
lib = pd.read_csv(f"{V}/results/v10_frip_offsets.tsv", sep="\t")
lib["date"] = ["250310"] * 3 + ["250731"] * 3 + ["250310"] * 3 + ["250731"] * 3
lib["geno"] = ["ctrl"] * 6 + ["mut"] * 6
lib["log2_nonM"] = np.log2(1 - lib.chrM_share_mapped)
print("\n(b) chrM")
for dd in ["250310", "250731"]:
    x = lib[lib.date == dd]
    print(f"  date {dd}: Spearman(offset, chrM) = {stats.spearmanr(x.offset_libsize, x.chrM_share_mapped)[0]:+.3f} (n=6)")
for scope, x in [("pooled", lib), ("250310", lib[lib.date == "250310"]), ("250731", lib[lib.date == "250731"])]:
    m, c = x[x.geno == "mut"].log2_nonM, x[x.geno == "ctrl"].log2_nonM
    print(f"  {scope}: mean log2(1-chrM) mut - ctrl = {m.mean() - c.mean():+.4f}")
print("\n(c) mutant-minus-control offset on the library-size scale (Welch 95% CI)")
for scope, x in [("pooled", lib), ("250310", lib[lib.date == "250310"]), ("250731", lib[lib.date == "250731"])]:
    a, b = x[x.geno == "mut"].offset_libsize.to_numpy(), x[x.geno == "ctrl"].offset_libsize.to_numpy()
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb); dfw = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    q = stats.t.ppf(0.975, dfw); d = a.mean() - b.mean()
    print(f"  {scope}: {d:+.3f} (SE {se:.3f}, df {dfw:.1f}, 95% CI {d - q*se:+.3f} to {d + q*se:+.3f})")
