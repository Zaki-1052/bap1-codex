<!-- investigations/regulatory_dna/geography.md -->
# Regions with a similar H2AK119ub increase can respond in opposite directions

**The H2AK119ub increase is a poor guide to the sign of the DNA change at these two kinds of regions.** In one comparison, both groups have a mean adult relative H2AK119ub increase of 0.406 on the same log scale. Their average adult changes in total modified CG are **−8.62 versus +6.28 points**. This narrows the explanation for the earlier result. A rule that always predicts more methylation from more ubiquitination misses sites with large departures in the opposite direction.

[Matched study](README.md) · [Choice of the additional local criterion](predictions.md#conditioning-within-increased-h2ak119ub-and-shared-genomic-neighborhoods) · [Separate chromatin collections](replication.md).

## From peak overlap to similar signal

I took the disjoint sets where control modification normally increases by ≥20 points, and required overlap with an adult full H2AK119ub gain peak and no loss peak. In the first selection the remaining windows were 971 of 3,138 with increased H3K4me3 and RING1B (KR) and 2,200 of 7,037 with lower H3K27ac (Ac). In these regions the median central-kilobase H2AK119ub increase was +0.275 vs +0.438. Some windows had negative changes. Peak overlap alone does not match local exposure.

I therefore required a local increase ≥0.1 and balanced on the mean of log₂(1 + relative signal) of control H2AK119ub and on its mutant minus control change, at both P12 and adult. The criterion is on the adult **difference**. A mean of log-transformed normalized signals is not an absolute fold change in nucleosome abundance. There are [six numbered adult and four P12 tracks per genotype](../acquisition/results/covariate_sources.tsv). Their labels are those of the original laboratory inputs. The smaller subset uses a higher increase cutoff ≥0.25. Terms for matching the DNA at both ages and sequence are as in the [primary comparison](methods.md). Chromatin variables are measured in both genotypes. They can reflect changes downstream of the same process.

| Outcome or balance check | KR | Ac | KR minus Ac |
|---|---:|---:|---:|
| Relative adult control H2AK119ub on log₂ scale | 2.290 | 2.290 | <0.001 |
| Adult H2AK119ub change | +0.406 | +0.406 | <0.001 |
| T in held-out controls at P12 (%) | 28.95 | 28.84 | +0.10 |
| T in held-out adult controls (%) | 64.06 | 64.28 | −0.22 |
| T genotype effect at P12 | −0.24 | +2.82 | −3.06 [−4.06,−2.07] |
| T genotype effect in adults | −8.62 | +6.28 | **−14.90 [−16.21,−13.58]** |
| Difference in T genotype effects by age | −8.38 | +3.46 | −11.83 [−13.39,−10.28] |
| Adult 5mCG genotype effect | −5.71 | +7.85 | −13.57 [−14.64,−12.49] |
| Adult 5hmCG genotype effect | −2.87 | −1.57 | −1.31 [−2.11,−0.50] |
| Adult ATAC change, log₂ ratio¹ | +0.345 | −0.156 | +0.501 |

¹ Mean fragments per million plus 0.25 per group in the central kb. T is total modified CG. DNA differences are percentage points. Intervals omit whole autosomes with fixed weights. The held-out adult H imbalance is −0.64 points. The two groups differ in accessibility and other marks, and each matched feature can still vary across individual windows.

**How common?** In assignment 11 with the female pools evaluated, 822 KR and 2,020 Ac sites met the local criterion. After common support, 682 and 1,181 retained positive weights. In those sets, 431/682 vs 103/1,181 had an observed T decrease over five points, and 62/682 vs 715/1,181 had an increase over five points. The remaining 189 and 363 were between the cutoffs. For 5mCG the corresponding counts were 397/682 vs 66/1,181 down and 64/682 vs 827/1,181 up. These counts are unweighted. Reweighting to the common profiles and averaging the eight assignments gives T decreases of 58.8% vs 14.8%, and increases of 11.7% vs 50.7%. A single sex and batch difference over a threshold is an observation, not a significant individual-site result. [All counts](results/geography_screens.tsv.gz) · [Per-window weights and estimates](results/upward_ub_weights.tsv.gz).

The contrast remains −15.77 [−17.12,−14.41] at the higher cutoff. Under the primary cutoff, adjusting further for control chromatin gives −12.41 and adding adult ATAC change gives −10.37. The minimum effective sizes fall from 359 and 439 in the principal comparison to 102 and 131 with ATAC. Adding all other local responses gives −6.53 with minimum effective sizes **34 and 45**. I regard this final estimate as poorly supported. It cannot settle whether a broader change of state accounts for the association. [Every balance and support check](results/geography_support.tsv.gz) · [All estimates](results/geography.tsv.gz).

### Does this require accepting the plotting-track scale?

The [same comparison using raw H2AK119ub fragment counts](../masking/ubiquitin.md) is now complete. At the original sites and with the frozen weights, mean raw log changes agree to within .001. A new test using **no H2AK119ub peak or plotting-track threshold** directly selects on a raw H2AK119ub increase of >0.5 log₂ and adequate coverage. After matching on control DNA, sequence features, raw control signal and raw genotype change, both groups gain 0.754 log₂ on average. The DNA effects are −7.46 versus +7.36 percentage points. [Figure and all 12 chromatin libraries](../masking/figures/matched_reads.pdf). The original and read-based analyses reuse the same biological material. Separate selections in disjoint sets of three library pairs also give large differences in DNA effects. One of the two held-out assays shows a residual difference of −0.130 log₂ in H2AK119ub between the groups. Keep the qualification “similar measured increases” at group level.

## Can genomic location account for the different effects?

I returned to the broad two groups irrespective of H2AK119ub peak overlap. I matched control chemistry, sequence and both control level and change in the H2AK119ub tracks but used a genomic stratum instead of a fixed DNA bin. Within each gene or each 200 kb interval the weights are required to sum to the same amount for both groups. A fixed average shift for each matched region cancels. Distinct local behavior in heterogeneous cells, errors and other unmeasured differences can remain.

* **Same annotated gene.** Require a complete 500 bp interval inside one protein-coding vM25 gene without overlap with another coding gene. The resulting T contrast is −11.99 [−13.00,−10.98], with minimum effective sizes 360 and 477. The first assignment supports 297 matched genes. This is an average across windows within genes, and does not imply that one gene has two opposing RNA outcomes.
* **Same non-overlapping 200 kb genomic bin.** The contrast is −11.17 [−12.23,−10.10], with minimum effective sizes 634 and 817. The first assignment supports 704 common bins. These fixed bins provide a physical neighborhood comparison and need not be regulatory domains.
* **Measured spatial context.** [Takei et al.](https://doi.org/10.1038/s41586-025-08838-x) provide normal cerebellar imaging profiles. I used the separate [replicate reconstructions](../polycomb/takei.md) and the combined granule-cell profiles. I mapped the 500 bp windows to complete bins and restricted to common coverage in the separate early and adult Hi-C and regional RNA data. The contrast after DNA and H2AK119ub balancing is −11.90. Including the normal spatial profiles and control Hi-C PC1 at both ages gives −11.76 [−12.36,−11.15]. At this resolution there is little change in the result. The difference in normal distance to the nuclear edge before the spatial adjustment is −0.007 μm in the first reference and −0.005 in the second. Reference RING1B intensity is slightly lower on average in KR in both, by 0.013 and 0.015 standardized units. These observations say nothing about spatial movement in the mutant. The two mouse imaging references are separate from the laboratory samples. [Reference file hashes and support](results/imaging_inputs.tsv).

## Implementation

Use [the original inputs](methods.md), the [Takei analysis](../polycomb/takei.md) through the common and separate medians, and the [gene intervals](../../results/core/genes.tsv.gz). Recomputed H2AK119ub terms include both ages' control and change, their squares and their product within age. The imaging comparison adds radial score, edge distance, Lamin B1, H2AK119u1, RING1B, H3K27me3, H3K4me3 and the two control PC1 measurements. The regional version also includes changes in PC1 and local RNA summaries. Neither conditions on a contact partner. See [the code](geography.py) and [contacts](../contacts/README.md) for the distinction.

~~~bash
source research/code/activate.sh
"$PY" -u "$RESEARCH/investigations/regulatory_dna/geography.py"
~~~

The [initial invocation](../../logs/regulatory_ub_part1.log) stopped because the existing panel reader selected the gain but omitted the loss column. The corrected run reads both from the full table, verifies gene and window identifiers and enforces the intended exclusion. [Completed](../../logs/regulatory_ub_paired_part1.log) · [Unsuccessful fits](results/geography_problems.tsv).
