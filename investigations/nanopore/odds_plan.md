<!-- investigations/nanopore/odds_plan.md -->
# Can saturation turn a fixed strand bias into different absolute gaps?

01:19 UTC on December 19. The [main estimates](results/key_slopes.tsv) reproduce the differences seen in the pilot. The holdout matching script has not finished and I have not inspected its estimates. The question below follows the main observation. It adapts the [earlier product identity](../sequence/predictions.md#disagreeing-observations-within-the-same-window) to a different comparison.

A fixed bias in the relative odds that strands are called modified could produce different *absolute* differences among dyads with different modification levels. I will test the sharper null that the high versus low score strand's odds multiplier is identical at every site with a given oriented 8-mer. The multiplier can vary freely among motifs. Neither measured total nor measured H needs to match between age groups under this null. Use technical preparation 1 for one strand and 2 for the other in a single mouse, then reverse this choice. Define

    p = T(high, prep 1) U(low, prep 2)
    q = U(high, prep 1) T(low, prep 2).

If p/q is constant for a motif then p(gain) q(loss) equals q(gain) p(loss) for any two sites with that motif. Evaluate the ratio of the sums of these products, not averages of ratios. To avoid pairing observations from the same molecule, require different chromosomes for the two sites, in addition to separate preparations for the two sides. Use the smaller count per age arm within each motif to weight its pair mean. Match the full forward sequence, including when the preferred strand is minus. Repeat for 10 and 12 bases to ask if additional flanks can explain the association. Assess missingness and selection from stricter matching.

I expect a ratio above 1 for total modification odds in gains relative to losses when orienting toward DNMT3A preference. Report the TET preference result, the same- and opposite-preference classes in the [holdout plan](holdout.md) and H versus M and H versus all other calls as diagnostics. A failure of a fixed multiplier could arise from calling and filtering that change with chemical state, neighboring modifications, tissue mixture or genomic features. Matched intervals are in different parts of the genome. This comparison cannot rule out all sequence-dependent error, identify an enzyme or measure reaction flux.
