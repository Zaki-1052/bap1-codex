# research/reviews/opus_audit/igg_new/verify/code/followup_pvalues.py
"""Verifier: exact one-sided binomial P(core >= observed) for IgG2 with the single core stack
(chr14:31,254,100-31,254,550, 0 N bp) removed, under three event-count definitions (counts from
followup_checks.log), against intact/deletion core:flank ratios R0 = 0.35, 0.5, 1.0."""
from scipy.stats import binom
Lc, Lf = 2704, 15433
for name, kc, kf, L in [("IgG2 value/300 stack removed", 10, 34, Lc - 450), ("IgG2 sum_max stack removed", 13, 56, Lc - 450),
                        ("IgG2 runs stack removed", 4, 24, Lc - 450)]:
    for R0 in [0.35, 0.5, 1.0]:
        p0 = R0 * L / (R0 * L + Lf); print(name, "R0", R0, "P=%.2e" % binom.sf(kc - 1, kc + kf, p0))
