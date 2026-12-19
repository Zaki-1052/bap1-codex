# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_atac_null_analyze.py
"""Summarise the ATAC null-locus scatter (v_atac_null.py output).
For loci with pooled ctrl1-6 core >= MINC and flank-B >= MINF collapsed fragments:
  log2 OR of (core/flankB) for ATAC_mut1 vs pooled mut2-6, and vs pooled ctrl1-6,
  and the same leave-one-out statistic for every other library vs its own label.
Reports the fraction of null loci with OR >= the Bap1 value (mut1 vs mut2-6 = 3.08) and
<= the Bap1 value (mut1 vs ctrl = 0.587), and a dispersion check: the variance of the
log OR across null loci relative to the binomial expectation (approximate, 0.5 pseudocount).
Usage: python v_atac_null_analyze.py NULL.tsv OUT.tsv"""
import sys
import numpy as np
import pandas as pd

MINC, MINF = 60, 250


def main():
    d = pd.read_csv(sys.argv[1], sep="\t")
    w = d.pivot_table(index="locus", columns="library", values=["core", "flankB"], aggfunc="sum")
    ctr = [f"ATAC_ctrl{i}" for i in range(1, 7)]
    mts = [f"ATAC_mut{i}" for i in range(1, 7)]
    pc, pf = w["core"][ctr].sum(1), w["flankB"][ctr].sum(1)
    keep = (pc >= MINC) & (pf >= MINF)
    w = w[keep]
    print(f"null loci kept: {keep.sum()} of {len(keep)} (pooled ctrl core>={MINC}, flankB>={MINF}); Bap1 pooled ctrl core 169, flankB 786")
    rows = []
    for lib in ctr + mts:
        own = ctr if lib in ctr else mts
        for refname, ref in (("own_label_loo", [x for x in own if x != lib]), ("controls_loo", [x for x in ctr if x != lib])):
            a, b = w["core"][lib] + 0.5, w["flankB"][lib] + 0.5
            c, e = w["core"][ref].sum(1) + 0.5, w["flankB"][ref].sum(1) + 0.5
            lor = np.log2((a / b) / (c / e))
            var_bin = (1 / a + 1 / b + 1 / c + 1 / e) / np.log(2) ** 2
            rows.append({"library": lib, "reference": refname, "n_loci": len(lor), "median_log2OR": lor.median(),
                         "sd_log2OR": lor.std(), "mean_binomial_sd": np.sqrt(var_bin).mean(),
                         "dispersion_ratio": lor.var() / var_bin.mean(),
                         "frac_OR_ge_3.08": (lor >= np.log2(3.08)).mean(), "frac_OR_le_0.587": (lor <= np.log2(0.587)).mean(),
                         "z_ge_bap1_mut1_vs_mut": ((lor - lor.median()) / lor.std() >= (np.log2(3.08) - lor.median()) / lor.std()).mean()})
    out = pd.DataFrame(rows)
    out.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 250)
    print(out.to_string(index=False, float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    main()
