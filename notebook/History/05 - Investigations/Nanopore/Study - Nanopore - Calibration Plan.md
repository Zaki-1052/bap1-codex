<!-- investigations/nanopore/calibration_plan.md -->
# Could a context-independent calling error invert the direct H comparisons?

02:00 UTC. The exact H/T decomposition and direct high-versus-low estimates have been inspected. The high share of H among scarce apparent modifications in the unmodified standard is a reason to quantify the dependence on error. There are no adequate standards for a context-specific correction. I will instead evaluate a restricted descriptive model in which a single, fixed call-confusion matrix acts on canonical C, M and H probabilities. Apply it to the already estimated, unadjusted pair means. This cannot test orientation-dependent sensitivity, preferential filtering, selective site coverage or different error structure in neurons.

Write the observed pair of percentages (T,H) as a fixed affine transformation of the true (T*,H*). Let (a,b) be the false positive percentages for T and H when the true state is unmodified. Assume the transformation has positive determinant, positive discrimination of M from unmodified C, and positive underlying modified fractions. The sign of the true share difference between a high and low group is then the sign of

    (H_high − b)(T_low − a) − (H_low − b)(T_high − a).

M and H interconversion is absorbed into the determinant under these assumptions. For the H amount the sign is that of dH − λ dT, where λ is the difference in probabilities of an H call on M versus unmodified C divided by the difference in probabilities of any modified call on those two bases. Report the values of λ and of the total false-positive rate required to bring the signs to zero. Let b run from zero to all of a for the latter calculation. Compare with the control tables as a sensitivity check only. Work from the per-mouse, per-screen pair sums, including their chromosome omissions. No human estimate is used to change a mouse measurement.
