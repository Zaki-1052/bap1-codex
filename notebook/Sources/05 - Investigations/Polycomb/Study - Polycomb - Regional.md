<!-- investigations/polycomb/regional.md -->
# Does an H3K27me3-enriched neighborhood predict new local signal?

**The evidence for simple spreading into an under-marked site is weak.** The normal developmental H3K27me3 change at 11–50 kb initially identifies active sites with larger Bap1-mutant H3K27me3 gains. That comparison changes substantially after matching local chromatin. The normal level at P21 identifies a strong *relative* difference between the center and its flanks, but much of this reflects how the outer region itself responds.

A model in which nearby repressive chromatin influences local accumulation is reasonable. In mouse embryonic stem cells, [Oksuz et al., Figures 2 and 6](https://doi.org/10.1016/j.molcel.2018.05.023) used inducible PRC2 recovery and targeted recruitment to test formation of H3K27me2/3 domains. That work distinguishes shorter-range spreading from longer-range contacts. In the Bap1 study no recruitment site was manipulated. The comparisons below test spatial predictions only. A separate [promoter contact analysis](pif.md) tests a related but distinct prediction.

## Testing the normal developmental profile

I used [Mätlik et al.](https://doi.org/10.1101/gad.350594.123) [GSE223485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223485) for normal cerebellar H3K27me3. The [library table](results/matlik_tracks.tsv) has five P7, four P12 and five P21 ChIP IP tracks and four, three and four input tracks. P7 granule cell progenitors were isolated by Percoll gradient. P12 and P21 samples were sorted NeuN-positive and NeuroD1-positive nuclei. Consequently an age contrast includes differences in the isolation method and biological population. These measurements do not provide an earlier timepoint for any of the Bap1 animals.

The summit lies in a 1 kb tile. The central 5 kb comprises this tile and two neighbors on either side. The outer interval pools tiles 11–50 on either side. I divided each track's mean in a region by its median over complete clean 5 kb bins on the same chromosome, added 0.1, and took log₂. I subtracted this value for the contemporaneous input from the IP value. For the current comparison, I first averaged replicate IPs 1 and 2 because they share an input. Then I averaged across input groups. The results are relative measures, not H3K27me3 stoichiometry.

The initial [reference comparison](results/normal_H3K27me3_all.tsv) tested whether increased Bap1-mutant H3K27me3 marks sites that normally lose this mark as granule cells mature. The P21-minus-P7 difference in the center's within-chromosome percentile gave Spearman ρ = −0.023 [−0.063, +0.018] with the local adult mutant-minus-control effect, using 4,752 active gain sites. The P21 level alone gave +0.288 [0.246, 0.329]. There is little support for a simple reversal of the normal local change. The earlier [Ramesh gene list comparison](results/published_compare_all.tsv) also tested complementary promoter-level predictions about developmental loss and Kdm6b.

Looking outside the central 5 kb gave a more interesting association. For the outer intervals, P21-minus-P7 log enrichment correlated +0.226 with the 4,001 bp H3K27me3 response at the summit. For the central 5 kb the equivalent coefficient was +0.059. The flanking change was reproducible when using disjoint sets of IP and input tracks (ρ = +0.918). It was also strongly related to GC content (ρ = −0.626). Tissue isolation and sequence-dependent effects could contribute.

[Initial and revised normalizations](code/external_sites.py) · [Matched 1 kb grid](code/regional_grid.py) · [Regional summaries](results/regional_summary_primary.tsv.gz) · [All spatial correlations](results/regional_correlations_primary.tsv) · [Age and sequence checks](results/regional_age_checks.tsv)

## Direct comparisons

There are 4,746 sites with adequate support in all three intervals, including the 3–10 kb neighbors. I used the original training chromosomes to set the upper and lower quarters of each reference variable. I measured the log₂ ratio of upper to lower group mean H3K27me3 signal in each adult Bap1 library and then compared mutant to control. The table gives the estimated genotype effect, including the direct effect on the center-to-flank ratio in the last column. Intervals there use four nominal library pairs.

| Normal H3K27me3 variable | Weights | Center | Outer | Center minus outer [95% interval] |
|---|---|---:|---:|---:|
| P21 minus P7 at 11–50 kb | Unadjusted | +0.383 | +0.149 | +0.234 [+0.144, +0.324] |
| Same | Local balance | −0.031 | +0.086 | −0.117 [−0.208, −0.027] |
| Same | Also regional variables | −0.052 | +0.001 | −0.053 [−0.113, +0.008] |
| P21 level at 11–50 kb | Local balance | +0.205 | −0.682 | +0.887 [+0.637, +1.137] |
| P21 outer minus center | Local balance | +0.040 | −0.514 | +0.554 [+0.317, +0.791] |
| Change in outer minus center from P7 to P21 | Local balance | +0.026 | +0.259 | −0.233 [−0.303, −0.162] |

The local match balances baseline and genotype changes in H2AK119ub and H3K27ac, P12 control H3K27me3, baseline accessibility, position, chromosome and sequence covariates. The larger regional match adds GC and CG content in the flanks, initial compartment, outer H2AK119ub, H3K27ac and accessibility and input DNA changes. For the P21-minus-P7 outer contrast, the first comparison uses 1,134 and 1,223 sites. The local match gives effective sizes of 623 and 604. The regional match reduces this to 326 and 323. Several specifications that add further variables or use the five reserved chromosomes have insufficient overlap. They have no effect estimate.

The P21 outer level gives an apparent increase in the relative center-to-flank ratio of +0.887 after local matching. The center alone changes by +0.205 [−0.037, +0.446]. The outer region changes by −0.682 [−0.757, −0.607]. Thus the magnitude of the relative increase provides weak evidence for a large independent effect at the center. Both attempts to also match initial adult H3K27me3 in a separate control-library subset had insufficient overlap. A normal H3K27me3-rich neighborhood could correspond to a high baseline from which a relative decrease is more likely. I would not interpret this as movement of modified histones.

Using the two sides of one site gave little evidence of preferential *inner* response toward the side showing more normal H3K27me3 accumulation 11–50 kb away. After local matching the adult log₂ contrasts were +0.004 at 1–2 kb, −0.005 at 3–10 kb, and +0.142 at 11–50 kb. This result differs from the strong localization to a side chosen using the adult H3K36me2 difference in the [paired comparisons](timing.md).

[Matching support](results/regional_balance.tsv) · [Effects at each interval](results/regional_effects.tsv.gz) · [Each library](results/regional_libraries.tsv.gz) · [Other features](results/regional_covariates.tsv.gz) · [Paired side effects](results/side_effects.tsv)

## Technical findings that change interpretation

- **P12 to P21 is sensitive to how the inputs are combined.** In the first split the estimates of P21-minus-P12 outer input abundance correlated −0.935 between halves. The IP-minus-input change correlated −0.249. This split kept the shared inputs together but used different replicate-number distributions at each age. Comparing nominal replicate numbers 1 and 2 against 3 and 4, using those numbers at both ages, gave +0.105 for input and +0.555 for IP-minus-input. Numbers at different ages do not establish that preparations were matched. The apparent trajectory depends on technical choices. [All splits](results/regional_age_concordance.tsv)
- **One input appears shared between studies.** GSM6957476 (P7 H3K27me3 replicate 3 input) and GSM9722306 (P7 H3K36me2 input) have r = 0.999999 in 1 kb tile means and r = 0.999998 after differencing adjacent tiles. For every other input pair the latter correlation was at most 0.534. The SRA spot counts, bases and original compressed sizes of the two runs under GSM9722306 sum exactly to those of the one run under GSM6957476. Do not treat the input-normalized profiles as independent. The P21-minus-P7 outer correlation with central Bap1 response was similar when leaving out the P7 third replicate. [Metadata](results/regional_input_sources.tsv) · [Profile comparison](results/regional_input_agreement.tsv) · [Sensitivity code](code/regional_validation.py)
- **This test was prompted by the data.** The first prediction concerned normal loss of H3K27me3 at the site itself. I looked at the flanks after seeing a difference between central and regional correlations. The [history](questions.md) records that chronology. The exploratory intervals condition on the examined regions, particular exposures and controls. They do not adjust for the whole search.
