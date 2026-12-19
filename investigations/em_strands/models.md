<!-- investigations/em_strands/models.md -->
# Does this indicate a different sequence preference of DNMT3A?

**The data support a weaker strand difference predicted by a DNMT3A score. A broader contraction of pre-existing differences accounts for much of it.** Neither the score nor similarity to a knockout in another tissue is sufficient to infer altered DNMT3A recognition. Here is the evidence separating these conclusions. [Main observations and figure](README.md) · [Methods](methods.md) · [Study history](plan.md).

## The reference sequence predicts part of a broader change

Let S be the plus-minus strand difference at an individual CpG, in points. In a single noisy library S² can greatly exceed the squared underlying difference. A product of separately measured differences from male and female pools suppresses the contribution of independent read sampling. It retains any reproducible biological variation and technical error common to both sexes. I computed one such product for each condition, batch and location before averaging. This is a way to ask whether the *pattern that recurs in the other pool* is weaker in mutants. It cannot estimate between-cell variation or test for a sex interaction.

Within normal gains, average S² estimated this way is 157.03 in controls and 83.22 in mutants. Its square root goes from 12.53 to 9.12 points. Removing the average plus-minus difference for **every one of the 4,096 possible 8-mers** still gives a drop from 9.21 to 7.01. In contrast, the part projected on just the four biochemical scores has root mean square 6.43 versus 4.16. The covariance of the changes shared by male and female samples is 23.05 points² in all, with 5.22 in those four scores and 14.80 remaining after adjusting for exact 8-mer. The 8-mer component includes the four scores. Do not add those two overlapping components. The more flexible fit absorbs variation specific to each sampled word, including any genuine site differences that coincide with the word in that sample. [Shared-signal estimates](results/shared.tsv.gz) · [Counts](results/shared_support.tsv).

**A single reduction fitted outside these regions and chromosomes is informative.** Using the 0.5% uniform sample on the other chromosomes, I fitted a proportional description of the mutant pattern from the control pattern with the same cross-sex products. Averaged over assessment sites this multiplies the strand difference by 0.710. It reduces the mean cross-sex product of the unpredicted change by **64.0%** [59.3, 68.7%] at gains. The optimum scale fitted within this group is 0.692 and accounts for 64.8% by this measure. A large change in one score can therefore arise from a fairly general reduction in differences. This is a fraction of a covariance averaged over eligible CpGs. It is neither a fraction of affected CpGs nor a measure of the percentage of a causal mechanism.

| Class, ≥3 calls on each strand in every pool | Mutant / control A coefficient | Mutant / control root mean square | Best linear scale on this group |
|---|---:|---:|---:|
| Normal gain | .642 | .728 | .692 |
| Stable | .572 | .809 | .736 |
| Normal loss | .696 | .740 | .627 |
| Gain, higher H3K4me3 and RING1B | .454 | .535 | .492 |
| Gain, lower H3K27ac | .635 | .799 | .756 |

The two chromatin groups exclude their intersection. Their difference in best scale is −.264 [−.342, −.185]. A common factor is an incomplete description. The corresponding gain-minus-stable contrast, −.045 [−.172, +.082], is imprecise. The larger absolute decline in gain windows is clearer than a specific fractional change there. The calculations use columns of different units, without dividing a genomic effect by a cell fraction. [Ratios and interactions](results/ratios.tsv) · [Other-chromosome predictions](results/scales.tsv) · [Implementation](proportions.py). Uncertainty here omits autosomes, keeping the observed libraries fixed.

## Does the difference follow a biochemical sequence or just the nearest bases?

The reference A score differs from that of DNMT3B, TET and the coarser DNMT1 preference. The scores correlate, so I fit them together. The signed DNMT3A coefficient shifts −1.484. The other coefficients change by +0.285 (DNMT3B), +0.754 (TET), and −0.567 (DNMT1). A control pairing the measurements with sequence 21 bases downstream yields −0.074 in A and +0.032 in TET. The intercept shifts by +0.031 points, with a pool interval of [−0.128,+0.190]. The original scale is one SD of a single orientation for each score. The numerical differences between enzyme coefficients do not rank their biological importance. [All fitted values](results/effects.tsv.gz).

* The [independent pilot reviewer](../../reviews/strand_audit/README.md) suggested fitting the part of the DNMT3A score that can be represented by single-base preferences separately from its residual. At ≥3 reads per strand throughout, without shifted controls, the main A effect is −1.463. The part associated with an additive pattern across the flanking bases has a coefficient change of −1.879 [−1.949, −1.810]. The residual estimate is −0.495 [−0.585, −0.406]. Fitting all individual base contrasts as nuisance terms gives −0.556 [−0.648, −0.464]. This substantiates the residual that was too uncertain in the pilot. These are coefficients on parts of the same scale, **not summands of the original coefficient**.
* In the [independent Dnmt3a deletion in cortical neurons](../direction/results/flank_basis.tsv.gz), the absolute control coefficient was much smaller and fell to nearly zero in the mutant. The additive and residual changes at P39 are −1.161 and −0.210. In the independent [older versus younger normal cerebellar comparison](age.md), the corresponding numbers are −4.764 and −1.144. A sequence preference reproducible in more than one system can accompany several changes in DNA regulation.
* [Four-pool estimates and all comparison sets](results/components.tsv) · [Sample assignments](results/component_splits.tsv.gz) · [Re-estimation](shared.py). The independent reference regressions have their own coverage masks. Comparing matched positions matters for the question of specificity.

## How much depends on different starting amounts?

First compare sites that normally gain T with those selected for apparent stability using all targets with ≥3 calls per strand throughout. Reweight sites in the two groups to have the same exact written eight-base sequence proportions. Then also balance baseline T and H from *other* pools. Use separate measurements for assigning and evaluating a baseline to avoid conditioning directly on the measured outcome.

| Matching information | Gain − stable in A coefficient change | Minimum effective CpGs, smaller arm |
|---|---:|---:|
| None | −1.253 [−1.340, −1.166] | 32,707 |
| Exact 8-mer | −1.197 [−1.279, −1.116] | 32,450 |
| Plus control total and H | −0.756 [−0.849, −0.662] | 19,709 |
| Plus independent strand difference and interactions | −0.525 [−0.616, −0.435] | 19,487 |
| Plus mutant change of total, estimated separately | −0.487 [−0.575, −0.398] | 19,193 |
| Restricted to external coverage, 8-mer only | −1.207 [−1.344, −1.070] | 9,413 |
| Plus independent control levels and external measurements | −0.462 [−0.636, −0.287] | 5,099 |
| All of these controls on external support | −0.372 [−0.546, −0.198] | 5,061 |

Matching substantially narrows the association. These are descriptive comparisons of selected locations. The fitted control A differences in the fifth and final rows are still 1.416 and 0.815 in the evaluation libraries. Thus matching the assigned measurements has **not** equalized the actual starting differences. The fifth row leaves a gap of −0.026 in mean control T and −0.503 in the estimated change of mean T despite a zero gap in the matched change measured in separate pools. Neither residual test establishes a specific effect of a trajectory after conditioning on the true state. [Estimates](results/balance.tsv.gz) · [Overlap and balance](results/balance_support.tsv) · [All assignments](results/balance_screens.tsv.gz) · [Method](balance.py).

## Could the underlying odds be unchanged?

Write f and o for the observed modified fractions on the favored and other strand of one site in one library. Imagine drawing a call from each strand independently. The probabilities of observing modification on just the favored or just the opposite strand are p = f(1−o) and q = (1−f)o. Let bars denote averages over sites. The gap is exactly

    mean(f − o) = p̄ − q̄ = (p̄ + q̄) × (2π − 1)
    π = p̄ / (p̄ + q̄)

With the strong sequence preference rule in the figure, π falls from 64.72% to 59.61% in normally gaining regions. The change in its factor contributes −2.976 points and the frequency factor −0.229 to the −3.205 point change in gap, using the average of the two conditions' values of the other factor. At the joint H3K4me3 and RING1B group this split is −4.316 and −0.103, whereas for lower acetylation it is −0.532 and −0.708. Changes of site weights within the average could also change π.

For a stricter test, if p/q is unchanged at *each CpG*, then the ratio of the two cross-products summed over common CpGs, Σ(p_mut q_ctrl) / Σ(q_mut p_ctrl), should be one. It has log₂ value −0.316 [−0.338, −0.293] in normal gains, −0.383 [−0.470, −0.296] with higher H3K4me3 and RING1B, and −0.066 [−0.128, −0.004] with lower H3K27ac. This tests a model of the measured marginal probabilities. It does not identify the number of actual molecules with only one strand modified, or rule out changes in composition with constant odds *within* latent states. [Absolute and conditional comparisons](results/sides.tsv.gz) · [Counts](results/sides_numerators.tsv.gz) · [Direct calculations](sides.py).

## Recovery of DNA

EM coverage varies widely across libraries. The fitted relationship between A and log₂ plus/minus depth changes by +0.0016 [−0.025, +0.028] over the four pairs. Depth alone is an incomplete check of selective recovery. With pUC19 the apparent mean protection gap of −13.28 points is dominated by a [specific anomalous region](../assay_qc/README.md). The pUC19 A coefficient shift is +0.025 on all 173 dyads and +0.198 [−0.104,+0.499] at the 163 remaining after removing the interval padded by 10 bp. The latter margin was exploratory. pUC19 differs from genomic DNA in composition and modification. I did not correct an entire genome using this control. [Full results](results/plasmid.tsv) · [Per-pool values](results/plasmid_pools.tsv) · [Underlying sites](results/plasmid_data.tsv.gz).

A failure of the constant-odds model on observed strand probabilities need not settle nonlinearity, mixtures, differing DNA recovery or site-dependent errors. See the [independent technical tests](../../reviews/em_alternatives/README.md), [additional matched neighbor comparisons](local_scale.md) and [new matched evoC measurements](../evoc_strands/README.md). [Written review](../../reviews/em_strands/assessment.md) · [Laboratory limitations](README.md).
