<!-- investigations/granule_dna/README.md -->
# The strand difference develops early in an independent granule-lineage series

**[Read the completed analysis of 1,213,304,075 paired spots](complete.md).** The average difference between strands increases by 8.32 points at normal gains and decreases by 3.18 points at normal losses. The 5mCG and 5hmCG contributions differ between this earlier developmental series and the lab's P12 to adult data. [Figure](figures/development.pdf) · [Common positions and controls](complete.md#chemistry-depends-on-the-comparison). Only one preparation per age. P7 is the source label for a protocol describing P5–7.

## Initial measurement and prediction record

**In the balanced initial set of 192 million read pairs, the strand pattern associated with normal gain emerges between P7 and P21.** This comparison comes from normal animals, with one library per stage and chemistry. It supports the timing and cellular relevance of the [normal cerebellar observation](../direction/README.md). It does not replicate a Bap1 effect. [Original predictions](predictions.md) · [Methods and checks](methods.md).

This section preserves the first comparison on three disjoint blocks per lane, covering 24 million read pairs per lane. I chose the equal prefix after the pilot and before the first comparisons by developmental group. Every technical sensitivity below can reuse the same reads. The [completed series](complete.md) includes this prefix.

## Which strand differs at P21?

The [Laas et al. preprint](https://doi.org/10.64898/2026.05.05.722847) and [public files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329502) describe precursor-enriched P7 cells and granule neurons at P21. Both age and enrichment differ. The source has two sequencing lanes for each of four chemical libraries. I reanalyzed raw reads because the deposited calculated 5hmC track has [asymmetric genomic support](../../reviews/mixture_critique/sources.md). The following comparison uses ordinary BS. Protection includes 5mC and 5hmC. It is independent of that processed track.

Use the laboratory's *separate* P12-to-adult control observations to specify regions normally gaining or losing ≥20 points in combined modification. Among CpGs with a directional DNMT3A preference of ≥1 score SD and a TET preference of ≥0.5 SD in the same direction, measure protection on the jointly favored side minus its partner at the very same CpGs across the two ages. Positive values refer to the strand favored in the reference assays.

| Population | Common CpGs per screen | P7 gap | P21 gap | Difference [95% genomic interval] |
|---|---:|---:|---:|---:|
| Normal gains | 5,848–6,128 | −0.08 | +8.63 | +8.71 [6.71,10.70] |
| Normal losses | 1,166–1,237 | −1.43 | −2.92 | −1.49 [−6.06,3.07] |
| Gain minus loss | | +1.35 | +11.55 | **+10.20 [5.07,15.33]** |

All differences are percentage points. With the continuous score in [the original regression](../em_strands/methods.md), using all 30,086–31,753 eligible gain sites per screen, the A coefficient goes from −0.48 to +5.34. It grows by +5.82 [5.18,6.47] per SD, versus +0.19 [−1.09,1.47] on the 6,088–6,398 loss sites. Direct difference +5.63 [3.99,7.28]. The intervals quantify chromosome-to-chromosome variation holding the actual preparations fixed. Only a few thousand sites with complete chemistry and strand support remain at this depth, sharply limiting chemical attribution.

[Estimates](results/first_three/main.tsv.gz) · [Counts](results/first_three/main_coverage.tsv.gz) · [Four assignments](results/first_three/main_screens.tsv.gz).

* Retaining just the first or second mate gives +6.37 and +5.56 for the change of A slope in gains, and taking just one lane gives +6.26 and +7.40. Dividing eligible read positions into earlier and later groups gives +5.98 and +5.04. The short versus long insert selections yield +5.24 and +3.82, and retaining Q30 gives +5.77. The narrower aligned-score gain-minus-loss comparison is more variable. Its two lane estimates are +19.75 [9.23,30.27] and +6.15 [−2.71,15.01]. Different restrictions change which CpGs qualify. [All alternatives](results/first_three/) · [Execution](../../logs/granule_first_checks_part1.log).
* The strong change in T itself also occurs on a much less restrictive set of positions. Require at least one call in each of the four chemical libraries, merging any observed strands, and ≥5 in both Methbase reprocessing tracks of the ordinary BS raw source. In normal-gain regions T goes from 33.59% to 43.89%. In the KR and lower acetylation groups it rises by **7.49 and 7.88** points, respectively. The first screen includes 6,677 and 11,551 CpGs. Our ordinary BS estimates on all the gain sites exceed Methbase by 1.30 and 2.43 points respectively at P7 and P21. They measure overlapping reads, with different mapping, reference builds, coverage and filtering. This difference matters for absolute amounts.
* For the provisional H comparison I subtract OxBS from BS at the same site, retaining negative differences. In windows with at least two such dyads the TET score association with H is 0.74 points lower in gains than losses at P7 and 1.16 higher at P21, taking differences **within each window** before fitting. The change of that contrast is +1.90 [0.24,3.56] points per SD. Both age-specific intervals include zero, and joint strand support is too low for an equivalent paired analysis of both groups. This is a much less certain endpoint. [Values](results/first_three/neighbors.tsv.gz) · [Matched coverage](results/first_three/neighbors_support.tsv).

The experiment does not identify a specific time of onset. P7 and P21 differ in lineage stage, preparation and cell composition. A young precursor preparation is particularly different from adult bulk nuclei. The data cannot establish that an individual neuron passed through the indicated intermediate states.
