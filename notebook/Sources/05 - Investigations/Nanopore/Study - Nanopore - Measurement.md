<!-- investigations/nanopore/measurement.md -->
# Which calling errors could reproduce the result?

There are two separate observations. The [first](amount.md) is a difference between the signs of H per DNA and H per modified CG. The [second](strand.md) is a difference between normal gains and losses in the orientation of total modification. Neither calculation alone rules out assay artifacts.

The tests below follow the observations and examine restricted error models. They use the deposited data. I have no true site-by-site mouse calibration. The [separate bisulfite evidence](../direction/predictions.md) matters more for the direction of total modification than any single restricted model.

## Could uniform misclassification reverse the ordering of H and H share?

Suppose the observed T and H rates are a fixed affine function of the two true rates. This includes a constant three-state misclassification matrix on unmodified C, M and H. Assume a positive determinant for the transformation and positive discrimination of M from C. Those assumptions describe a detector that retains the ordering of the two measurement axes jointly. They do not specify its accuracy.

Let a and b be the percentages of unmodified bases falsely called T and H. Let h and l label the high and low TET-preference groups. The sign of the true H-share difference, when both denominators are positive, is the sign of

    (Hh − b)(Tl − a) − (Hl − b)(Th − a).

The remaining factor is the positive determinant. In particular, if a and b are zero, uniform M–H interconversion alone preserves this sign. At normal loss both dH and dT are negative, where d denotes high minus low. The smallest share contrast for a given a would have b = a. Solving for a zero gives 1.88% false T between dyads and 11.39% across strands, averaged over mice and screens. The pooled [WGA negative standard](results/wga_controls.tsv) rate was 0.56%. The bins over 70% GC gave 1.14%.

For H per DNA, define λ as the difference in probabilities of an H call on M versus C, divided by the difference in probabilities of any modified call on the same two states. The sign of the true H difference equals the sign of dH − λ dT. Bringing the direct H gap to zero would require λ of 0.460 [0.450, 0.469] for different dyads and 0.280 [0.237, 0.322] for opposite strands. For illustration, treating the published methylated standard as 97% called M and 1.1% called H, together with the negative WGA totals, gives λ ≈ 0.009.

These quantities are conditional thresholds, not estimated mouse parameters. I left all mouse rates unchanged. A detector can have low global error and much larger errors at particular sequences or on one strand. [Plan](calibration_plan.md) · [Calculation](calibration_bounds.py) · [Thresholds by animal and screen](results/calibration_splits.tsv) · [Uncertainty](results/calibration_bounds.tsv) · [Synthetic checks](logs/calibration_bounds.log)

## Could each strand have a different error matrix at each sequence?

This [follow-up](rank_plan.md) specifically concerns the difference in total modification between strands. It allows every exact forward 8-mer to have its own reporting behavior, different for the two strands. It also allows true H asymmetry. The restriction is that the true total modified fraction be the same on the two strands of a CpG, and the expected reported rates be affine functions of its underlying base-state probabilities at fixed sequence.

If the two true totals are equal, three numbers describe a dyad for this purpose. They are T and the two strand-specific H fractions. For any one word, the four observed quantities

    (mean T, mean H, H₊ − H₋, T₊ − T₋)

then have expectations in an affine space of dimension at most three. The same holds if the true T difference is constant within that word. Take four differences between sets of sites with that word. The 4 × 4 matrix of population differences must have determinant zero, irrespective of the unknown coefficients. A sum of signed determinants would also have expectation zero under independent, unbiased sampling of the input group means.

### How I estimated the restriction

For one mouse at a time I defined four reference groups with the other mouse's rates, outside every selected age tail. They have (i) T ≤20%, (ii) T ≥80% and H ≤5%, (iii) H ≥15% and at least ten points more H on the minus strand, or (iv) H ≥15% and at least ten points more H on the plus strand. The last two groups exclude the first two. These yield three reference contrasts relative to (i). For the fourth row I used the normal gain minus loss difference in the target mouse.

The five inputs (four reference groups and the age comparison) each use a different chromosome fold. I assigned the 19 autosomes cyclically to five folds and used ten rotations, forward and reversed. I required at least five reference dyads per input group in each exact motif, and at least one gain and one loss. The common eligibility rules require both strands and at least two retained sites per tile. I used the smaller number of gain and loss sites in the comparison fold as the weight of that word and assignment. A reference group is shared in the first three differences. The determinant is multilinear in each group mean because all terms using the same row twice cancel.

I oriented each 4 × 4 determinant toward the higher DNMT3A score and took the weighted mean over contributing words and fold rotations. **The zero prediction applies to this numerator.** The weighted mean of the 3 × 3 reference determinants using the first three columns provides a scale for interpretation. Dividing the former by the latter and multiplying by 100 gives a residual on a percentage-point scale. It need not equal a true amount of asymmetry. I report per-mouse estimates averaged over the four laboratory screens and then the two-mouse mean. Each chromosome omission recalculates the statistic. This follow-up uses all 19 chromosomes.

### Results and limits

In the same-preference class, counting T and H per *all tabulated outcomes* gave a mean numerator of 0.000597 [0.000555, 0.000639], in fraction units to the fourth power. Its denominator was 0.00743 [0.00716, 0.00770]. Positive reference determinants account for 89.9% of the matched weight. The ratio of signed to absolute reference determinant sums averaged 0.922. A near-zero denominator doesn't explain the result.

| Denominator | Minimum valid per strand per library | Scaled residual, same preferences | Opposite preferences | Reference plus without preference labels |
|---|---:|---:|---:|---:|
| All reported outcomes | 5 | +8.02 | +7.56 | +0.12 |
| All reported outcomes | 1 | +8.35 | +7.59 | +0.12 |
| Valid calls | 5 | +6.11 | +6.89 | +0.03 |
| Valid calls | 1 | +4.88 | +6.67 | +0.01 |

For the first comparison the two mice give +8.19 and +7.86, average +8.02 [7.60, 8.45]. The reference-plus residual is +0.12 [−0.03, +0.28]. An independent determinant calculation gave +8.00 using all 120 role permutations, +8.02 and +8.04 under two other chromosome partitions. A minimum of 20 reference sites through all 120 assignments retained about 217 contexts on average and gave +8.78. [Estimates](results/rank_check.tsv) · [Omissions](results/rank_omissions.tsv.gz) · [Direct checks](results/validate_rank.tsv)

A fixed 8-mer-specific affine reporting process with equal true T on both sides doesn't describe these data well under the stated sampling assumptions. More complex technical explanations remain. For example, filtering can depend on chemistry. The all-outcome denominator counts reported deletions, other bases, missing calls and confidence failures, but cannot recover missing molecules or exclude sequence-dependent selection into the usable sites. The valid-only denominator can introduce nonlinear response when confidence depends on true state. Read neighborhoods extend beyond 8 bp. The analysis combines two preparations per mouse, with potentially varying depth fractions and calibration. The mean of either strand can also depend on which cell types or alleles were sampled.

The [first implementation](rank_check.py) checks 2,500 simulated affine transformations with and without an injected deviation. The [second implementation](validate_rank.py) reconstructs one chromosome's aggregates independently, checks direct 4 × 4 determinants against cofactor expansions, changes chromosome partitions and increases reference-support requirements. [Verification log](logs/validate_rank.log)
