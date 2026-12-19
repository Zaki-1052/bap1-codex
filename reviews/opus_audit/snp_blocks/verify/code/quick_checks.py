# research/reviews/opus_audit/snp_blocks/verify/code/quick_checks.py
"""Verifier quick checks (independent code): Fisher p-values of the chr8 carrier tables, adult/P12 RNA DE
enrichment in chr8:49-69 Mb (midpoint rule and any-overlap rule), and the ATACmut1 5v6 sensitivity on
Astra's per-library ATAC values (selection rule re-implemented from the README text, plus variants).
Usage: python quick_checks.py <out_dir>
"""
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)

out = Path(sys.argv[1])
# 1. Fisher p for quoted tables (mutant carriers, mutant non-carriers / control carriers, control non-carriers)
for lab, (a, n1, b, n2) in {"chr8:57 22/25 vs 1/25": (22, 25, 1, 25), "chr8:49 17/18 vs 1/14": (17, 18, 1, 14),
                             "chr8:34-36 24/25 vs 11/25": (24, 25, 11, 25), "chr8:69 25/25 vs 11/25": (25, 25, 11, 25),
                             "chr8:57 if Ring1Bmut1-3 one animal 22/23 vs 1/25": (22, 23, 1, 25)}.items():
    o, p = fisher_exact([[a, n1 - a], [b, n2 - b]])
    log("fisher", lab, "two-sided p =", f"{p:.3g}")
# 2. RNA DE enrichment
A = pd.read_csv("/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv", sep="\t")
A = A[A.in_model.astype(str).str.upper() == "TRUE"]
A = A[A.padj.notna()]
rows = []
for rule in ["midpoint", "overlap"]:
    for lo, hi in [(49e6, 69e6), (44e6, 72e6)]:
        if rule == "midpoint":
            mid = (A.start + A.end) / 2
            ins = (A.chrom == "chr8") & (mid >= lo) & (mid < hi)
        else:
            ins = (A.chrom == "chr8") & (A.end > lo) & (A.start < hi)
        sig = A.padj < 0.05
        t = [[int((ins & sig).sum()), int((ins & ~sig).sum())], [int((~ins & sig).sum()), int((~ins & ~sig).sum())]]
        o, p = fisher_exact(t)
        # autosomes only as background
        auto = ~A.chrom.isin(["chrX", "chrY", "chrM"])
        t2 = [[int((ins & sig).sum()), int((ins & ~sig).sum())], [int((~ins & sig & auto).sum()), int((~ins & ~sig & auto).sum())]]
        o2, p2 = fisher_exact(t2)
        rows.append(dict(rule=rule, interval=f"chr8:{lo/1e6:.0f}-{hi/1e6:.0f}", sig_in=t[0][0], tested_in=sum(t[0]),
                         sig_out=t[1][0], tested_out=sum(t[1]), OR=o, p=p, OR_autosomal_bg=o2, p_autosomal_bg=p2))
R = pd.DataFrame(rows)
R.to_csv(out / "rna_de_recount.tsv", sep="\t", index=False, float_format="%.4g")
log("RNA DE recount\n" + R.to_string())
# 3. ATACmut1 sensitivity
X = pd.read_csv("/data2/codex/research/investigations/fragments/results/ATAC_ratios.tsv.gz", sep="\t")
keys = ["numerator", "denominator", "method", "metric"]
rows = []
for k, g in X.groupby(keys):
    v = g.set_index("sample").value
    if v.index.duplicated().any():
        raise RuntimeError(f"duplicate samples in {k}")
    c = v[v.index.str.startswith("ATACctrl")]
    m = v[v.index.str.startswith("ATACmut")]
    if len(c) != 6 or len(m) != 6:
        continue
    m5 = m.drop("ATACmut1")
    d6 = m.mean() - c.mean(); d5 = m5.mean() - c.mean()
    rows.append(dict(zip(keys, k), d6=d6, d5=d5, sdc=c.std(ddof=1),
                     pos_mut1=(m["ATACmut1"] - c.mean()) / d5 if d5 != 0 else np.nan,
                     pos_ctrl1=(c["ATACctrl1"] - c.drop("ATACctrl1").mean()) / (m5.mean() - c.drop("ATACctrl1").mean()),
                     # leave-one-out of each other mutant as a reference distribution for 'change on dropping one mutant'
                     **{f"chg_drop_{s}": 100 * ((m.drop(s).mean() - c.mean()) - d6) / d6 for s in m.index}))
S = pd.DataFrame(rows)
sel = S[S.d5.abs() > 2 * S.sdc / np.sqrt(6)]
log(f"contrasts {len(S)}, selected {len(sel)}")
q = lambda x: f"median {np.nanmedian(x):.3f} IQR {np.nanpercentile(x,25):.3f} to {np.nanpercentile(x,75):.3f}"
log("ATACmut1 position", q(sel.pos_mut1))
log("ATACctrl1 position", q(sel.pos_ctrl1))
for s in [c for c in S.columns if c.startswith("chg_drop_")]:
    log(f"{s}: % change of delta on dropping this mutant (selected contrasts)", q(sel[s]), " | abs median", f"{np.nanmedian(sel[s].abs()):.2f}")
# selection-independent: all contrasts
log("ATACmut1 drop, ALL contrasts:", q(S.chg_drop_ATACmut1))
# selection on 6v6 delta instead (includes ATACmut1 in selection)
sel6 = S[S.d6.abs() > 2 * S.sdc / np.sqrt(6)]
log(f"selection on d6 (n={len(sel6)}): ATACmut1 position", q(sel6.pos_mut1), "drop change", q(sel6.chg_drop_ATACmut1))
fr = S[(S.numerator == "FrankLate") & (S.denominator == "FrankEarly") & (S.method == "proper") & (S.metric == "core_ratio")]
log("Frank late/early proper core_ratio d6, d5:", fr[["d6", "d5"]].to_string())
S.to_csv(out / "atac_sensitivity_recomputed.tsv.gz", sep="\t", index=False, float_format="%.5g")
