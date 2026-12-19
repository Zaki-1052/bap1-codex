# research/reviews/opus_audit/astra_unreviewed/verify/code/v_small_checks.py
"""Verifier's quick L1 checks: nsd_check KR-Ac (-1.36 [-2.08,-0.63]) and perturbation_rna 249/455."""
import numpy as np, pandas as pd
from scipy import stats
R = "/data2/codex/research/investigations"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/verify/results"

# ---- nsd_check: first assignment (11), normal gain, complete windows (every lab dyad encoded on both
# strands in both tracks: shared == n), KR = flag_both & ~flag_ac_loss, Ac = flag_ac_loss & ~flag_both.
d = pd.read_parquet(f"{R}/nsd_check/results/windows.parquet")
g = d[d.gain11 & (d.shared == d.n)].copy()
g["chg"] = 100 * (g.ncko_raw - g.ncwt_raw)
print("normal gain complete / nominated:", len(g), "/", int(d.gain11.sum()), "; mean change", round(g.chg.mean(), 3))
kr = g.flag_both & ~g.flag_ac_loss; ac = g.flag_ac_loss & ~g.flag_both
print("KR n", int(kr.sum()), "mean", round(g.chg[kr].mean(), 3), "; Ac n", int(ac.sum()), "mean", round(g.chg[ac].mean(), 3))
def stat(x):
    return x.chg[x.flag_both & ~x.flag_ac_loss].mean() - x.chg[x.flag_ac_loss & ~x.flag_both].mean()
full = stat(g); chs = sorted(g.chrom.unique())
loo = np.array([stat(g[g.chrom != c]) for c in chs])
se = np.sqrt((len(loo) - 1) / len(loo) * ((loo - loo.mean()) ** 2).sum()); q = stats.t.ppf(.975, len(chs) - 1)
print(f"KR - Ac: {full:.3f} [{full - q*se:.3f}, {full + q*se:.3f}] (jackknife over {len(chs)} autosomes)")
# alternative completeness rule (ncwt_paired == ncko_paired == n) to test sensitivity of the window count
alt = d[d.gain11 & (d.ncwt_paired == d.n) & (d.ncko_paired == d.n)]
print("alt complete rule n:", len(alt))
pd.DataFrame([dict(check="nsd_KR_minus_Ac", n_gain=len(g), n_KR=int(kr.sum()), n_Ac=int(ac.sum()), estimate=full, lo=full - q*se, hi=full + q*se)]).to_csv(f"{OUT}/nsd_check.tsv", sep="\t", index=False)

# ---- perturbation_rna: raw Brd4 LFC <= -0.585 among adult autosomal protein-coding genes with Bap1
# baseline >= 10 and Brd4 control CPM >= 1 (auditor's inferred population), vs the 7,750 common population.
j = pd.read_csv(f"{R}/perturbation_rna/results/stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz", sep="\t")
print(j[["baseline", "brd4_baseline", "etv1_baseline", "top1_2b_baseline"]].describe().round(3).to_string())
a = j[(j.stage == "adult")]
print("adult rows", len(a), "; biotypes", a.biotype.value_counts().head(3).to_dict(), "; chroms", sorted(a.chrom.unique())[:3], "...")
