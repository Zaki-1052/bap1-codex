<!-- investigations/nanopore/decomposition.md -->
# Splitting the 5hmCG slope without dropping zero-modification sites

At 00:43 UTC on December 19 I have inspected small portions of three chunks of CBM2 replicate 1 to check format and stranded coverage. I have not inspected any outcome by group or score. This extends [the initial predictions](predictions.md). The bedMethyl contains raw valid depths below five. Use ≥5 on each strand per library as proposed. I will examine the full eligible set before narrowing to sites with explicitly defined H shares.

For dyad i, write Hᵢ for 5hmCG calls per valid call, Mᵢ for 5mCG and Tᵢ = Mᵢ + Hᵢ. Use the mean of the two strand rates. Within a 500 bp tile g with equal dyad weights, write s_g = ΣHᵢ/ΣTᵢ. If there are no modified calls both components below are zero.

    Hᵢ = s_g Tᵢ + (Hᵢ − s_g Tᵢ).

Regress both components on the same design that estimates the within-tile H slope. The first gives the contribution associated with the amount of modification at the tile's average H share. The second measures how modified composition varies within the tile. The fitted slopes sum to the H slope. The second term sums to zero within the tile. Its cross-product with any predictor x equals the cross-product between x and the H/T share centered inside each tile and weighted by T. Zero-T dyads contribute no mass to this cross-product, even when x is strongly predictive of T. Solving the normal equations with T weights instead gives the slope of share within tiles per unit of preference. Contrast this with estimates that condition on T > 0 for each dyad. It is an accounting identity for the called DNA, with no assumption about enzyme flux, order or causation.

Repeat on individual strands in each dyad. Let s_d = (H₊ + H₋)/(T₊ + T₋) and D denote a plus-minus difference. Then

    D(H − s_d T) = 2 T₊ T₋ / (T₊ + T₋) × D(H/T).

The left side is zero if either T is zero. Use this formula directly, avoiding the undefined rate on the right. For the same-dyad slope the composition-weighted regression weights each difference by twice the product of T values divided by their sum, then uses the original within-tile weights. A global strand offset should be small and will be checked. Estimate fixed-effect differences without a global intercept for the exact cross-product decomposition. Conditional on fitted predictors there can be attribution between channels through errors or confounding. Both components here are descriptions of the fitted data.
