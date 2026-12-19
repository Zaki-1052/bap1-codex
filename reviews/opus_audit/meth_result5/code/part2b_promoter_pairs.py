# research/reviews/opus_audit/meth_result5/code/part2b_promoter_pairs.py
"""Part 2b. Pool-level replication of the actual-promoter (1 kb upstream)
state contrast. Uses the run-5 per-sample regional fractions (rounded to
0.001 by modality) and the four sex x batch matched control/mutant pairs.
Unweighted mean over promoters measured in both pools of a pair.
"""
import numpy as np
import pandas as pd

from common import DS, PAIRS, STATES, write

EX = DS / "modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.promoters.annotation/Extract_20260402_190513"
rows = []
for mark in ("mc", "hmc"):
    st = pd.read_csv(STATES / f"prom_{mark}_states.tsv", sep="\t")
    st = st.drop_duplicates(["chr", "start", "end"])[["chr", "start", "end", "chromatin_state"]]
    ex = pd.read_csv(EX / f"Extract_{mark}_regional-frac_20260402_190513.tsv.gz", sep="\t")
    ex["chr"] = "chr" + ex["Chromosome"].astype(str)
    ex = ex.drop_duplicates(["chr", "Start", "End"])
    j = st.merge(ex, left_on=["chr", "start", "end"], right_on=["chr", "Start", "End"], how="inner")
    print(mark, "states", len(st), "joined", len(j))
    for s in ["Active_Promoter", "Repressed_Promoter", "Unmarked", "ALL"]:
        t = j if s == "ALL" else j[j.chromatin_state == s]
        for p in PAIRS:
            c = t[f"evoC-Bap1-ctrl-{p}_num_{mark}_region_frac"]
            m = t[f"evoC-Bap1-mut-{p}_num_{mark}_region_frac"]
            ok = c.notna() & m.notna()
            d = 100 * (m[ok] - c[ok])
            rows.append({"mark": mark, "promoter_state": s, "pair": p, "n_promoters_measured": int(ok.sum()),
                         "mean_diff_pp": d.mean(), "median_diff_pp": d.median(),
                         "pct_positive": 100 * (d > 0).mean(), "pct_zero": 100 * (d == 0).mean()})
out = pd.DataFrame(rows)
write(out, "p2b_promoter_state_per_pair.tsv")
print(out.to_string())
