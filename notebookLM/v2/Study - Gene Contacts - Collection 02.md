# Study - Gene Contacts - Overview

<!-- investigations/gene_contacts/README.md -->
# Which part of the DNA change follows a gene?

**The change in 5hmCG share tends to follow a gene even across stretches that contact another gene more often. Total modified CG is less coherent along the gene.** It varies more locally and, in some comparisons, tracks the more frequent contact across the gene boundary. The measurements in unperturbed granule neurons help explain why. Genes with high normal expression tend to lose more of their 5hmCG share. Within one gene, the positions with greater acetylation in an independent developmental reference tend to gain more total modification.

[The motivating observation](../discordance/chemistry.md) · [Plan and decisions as results came in](plan.md) · [The role of normal activity](activity.md) · [Methods and reproducibility](methods.md) · [Independent review](../../reviews/synthesis_partner_check/README.md)

![Differences in how the adult DNA response follows a gene and a Hi-C partner](../../synthesis/figures/contact_choice.png)

[Figure PDF](../../synthesis/figures/contact_choice.pdf) · [SVG](../../synthesis/figures/contact_choice.svg) · [Panel A](../../synthesis/data/contact_ranges.tsv) · [Panel B](../../synthesis/data/contact_matched.tsv) · [Code](../../synthesis/code/figures.py). The three-bin geometry is schematic. A single gene can contribute to more than one contact group.

## When gene membership and physical contacts disagree

The earlier [contact study](../contacts/contacts.md) showed an association between control Hi-C and similarity of the adult DNA response at equal genomic distance. The [new within-gene test](../../reviews/synthesis_gene_check/README.md) found that positions in the same gene as an H2AK119ub gain peak have more similar changes in 5hmCG share than equally distant positions in another gene. Gene identity and contact preference usually point to the same partner. Their disagreement gives the more informative comparison.

I divided the autosomes into 5 kb bins. One partner must be inside the same nonoverlapping protein-coding gene as the focal bin. The other must be inside a different such gene, exactly the same genomic distance from the focal bin on the opposite side. All three bins fall inside the respective gene bodies away from the transcription starts, with at least ten common CGs per bin. **This broader comparison does not select on an H2AK119ub gain or any DNA change.** It has 311,244 comparisons at 3,394 focal genes. Within each reported group, each focal gene has the same weight.

At each position the adult response is the difference between mutant and control. I measured it at the focal bin in DNA batch 1 and at both partners in batch 2, then exchanged the batches. For each assignment I calculated the rank correlation of the focal and same-gene responses and subtracted the corresponding correlation for the other gene. I averaged the two differences. Positive values favor the same gene. A bigger difference can reflect stronger correlation with one partner or weaker correlation with the other.

| Contact criterion | Comparisons | Focal genes | Advantage for 5hmCG share | Advantage for total CG | Share minus total [95% genomic interval] |
|---|---:|---:|---:|---:|---:|
| All | 311,244 | 3,394 | +.346 | +.060 | +.286 [.261, .310] |
| P13 favors same gene | 235,688 | 3,093 | +.379 | +.084 | +.294 [.267, .321] |
| P13 favors other gene | 75,556 | 1,938 | +.239 | −.017 | +.256 [.214, .299] |
| Both ages favor other gene | 52,079 | 1,657 | +.190 | −.033 | +.223 [.184, .262] |
| P13 favors other gene by >1.5× | 30,955 | 683 | +.192 | −.105 | +.297 [.219, .374] |
| Both ages favor other gene by >1.5× | 17,964 | 516 | +.171 | −.117 | +.288 [.180, .395] |

[Exact ranks and intervals](results/ranks_grid.tsv) · [Individual correlations, absolute errors and repeatability](results/repeat_grid.tsv) · [Assignment-specific values and alternative geometries](results/estimates.tsv.gz) · [Pair counts, agreement and contact ratios](results/preference.tsv).

Both contact maps use **controls**, each with three Hi-C libraries. When P13 favors the other gene by more than 1.5-fold, adult contacts agree with that choice at 89.6% of gene-weighted positions. Requiring agreement in the last row is a restriction, so that row cannot measure agreement independently. The threshold is a check on contrast strength. The first result across all positions favoring the other gene does not resolve a preference for total CG (−.017 [−.049, .015]). Tightening the P13 cutoff to twofold reduces the total contrast to −.045 [−.095, .005] in 385 genes. The ordering across thresholds is far from deterministic.

**In the last row, the two measurements actually rank the partners differently.** The two correlations for the 5hmCG share are .385 versus .214. For total they are .025 versus .142. The 5hmCG share is H/(M+H), where H and M are fractions of all CGs measured as 5hmCG and 5mCG. The total includes rare untyped modified calls. Using H alone also gives an advantage to the same gene. The contrast between chemical readouts cannot be attributed solely to division by the sum.

How often is the response closer? In the last row, the same-gene partner is closer **53.6%** of the time for share and **47.5%** for total. The gene-weighted mean absolute difference in share is 2.85 points within the gene and 3.13 across the boundary. In total it is 3.04 and 2.84. These are weighted means over 17,964 comparisons and the two batch assignments. They are small differences for an individual position. They give no estimate of the fraction of cells with a regulatory loop.

## What survives more demanding controls?

* **Same genes, same separation.** A [second implementation](../../reviews/synthesis_partner_check/README.md) identified 237 focal genes with both strong choices at the same genomic distance from the relevant focal positions in the same pairs of genes. The 5hmCG share advantage was +.346 versus +.282 depending on the preferred contact, and total gave +.133 versus −.074. The latter change is +.207 [.061, .353]. The direct difference between the two changes, −.143 [−.332, .045], is unresolved. This distinction is important. The evidence for different **partner rankings where the assignments conflict** is stronger than evidence that contact preference affects these two measurements differently. Holding the focal bin fixed as well as gene identities makes the direction of the selected contacts much less reliable. [Exact comparisons](../../reviews/synthesis_partner_check/results/exact.tsv).
* **One occurrence per gene.** Drawing only disjoint gene pairs and one triplet per pair, the 128 draws where P13 favors another gene by >1.5-fold retain median advantages +.191 for share and −.083 for total, with a median of 598 pairs. Requiring high coverage in each bin, similar counts on both sides, at least 20% typed modification and the full Hi-C footprints inside their respective genes gives +.278 and −.100. The draws measure sensitivity to reuse of positions and genes. [All draws and filters](../../reviews/synthesis_partner_check/results/draw_summary.tsv).
* **Resolution.** A single Hi-C pixel makes a noisier choice. Without balancing the raw single pixel for local coverage, >1.5-fold disagreement gives +.269 and −.011. With ICE but one pixel the values are +.267 and −.036. On 3 × 3 raw patches the estimates are +.194 and −.071, close to the primary +.192 and −.105. Patches can straddle gene ends. Requiring all 15 kb on both axes to fall in the assigned gene retains a +.264 advantage for share in the broader any-disagreement test. [Estimates](results/estimates.tsv.gz) · [Pixel checks](../../reviews/synthesis_partner_check/results/contact_check.tsv).
* **Measurement noise.** With P13 preference for the other gene >1.5-fold, I obtained +.188 and −.167 by scaling each between-batch covariance by estimates of the repeatable signal SDs. This model assumes comparable biological patterns and independent errors across the two batches. Comparing the sexes separately yields +.135 and −.087 in females, +.171 and −.060 in males. Contrasts of sex or batch within a genotype give advantages within ±.039 here. None prove that samples have the same cell composition. [Covariance checks](results/repeat_grid.tsv) · [Sex and batch](results/technical.tsv).

## Where I would draw the line

**The much smaller original peak comparison has less evidence where contact and gene disagree.** Retaining peaks with measured contacts on both sides and ten mirrored CpG pairs leaves 633 of the original 746 comparisons with defined shares. Across all 633, the advantage is +.271 [.176, .367] for share and +.168 [.070, .265] for total. Where P13 contact favors the other gene it is +.127 [−.037, .291] and +.032 [−.178, .243] in only 193 pairs. Requiring >1.5-fold preference leaves 61 and the estimated share advantage is negative (−.120 [−.382, .142] with the ranks held fixed). I would keep the strong finding tied to the broader intragenic grid. [Peak estimates](results/repeat_peak.tsv) · [Exact ranks](results/ranks_peak.tsv).

A single spatially uniform response misses both the gene and the contact comparisons. But a continuous difference in chromatin activity or cellular representation that is organized by gene and by chromatin domain could give both. In particular, [normal granule activity](activity.md) accounts for much of the association. Hi-C records contact frequencies in bulk nuclei. It does not demonstrate direct regulatory action, the physical distance in any one neuron or that two DNA modifications arise in the two ends of a single contact.

[Relevant experiments in other systems](../../literature/synthesis.md#genes-and-contact-neighborhoods) · [Reproduce the study](methods.md).

## Does the other gene still have more contacts in mutants?

Yes at most of the comparisons with strong control preference, to the resolution of these maps. A [late critique](../../reviews/synthesis_final_critique/assessment.md) motivated this check. I recomputed both ages and genotypes on one common mask, retaining 310,233 triplets at 3,390 focal genes. With >1.5-fold preference for the other gene in both control groups, 17,907 comparisons at 517 genes remain. The altered support and expected contacts move a few comparisons across the cutoff. The corresponding number on the control-only mask is 17,964 at 516 genes.

* In young mutants 17,799/17,907 remain in the same direction, and in adult mutants 17,561/17,907. With equal weight per focal gene these become 99.0% and 98.7%. The percentages still meeting the >1.5-fold threshold are lower, 80.0% and 79.1%.
* Requiring >1.5-fold preference in **all four groups** leaves 14,300 comparisons at 449 genes. The same-gene advantage for the 5hmCG share is +.163 [.069, .258]. Total modified CG instead gives −.136 [−.218, −.053]. Their difference is **+.299 [.197, .401]**. The same-gene partner is closer in 53.3% versus 47.4% of weighted comparisons. Requiring only the direction to agree leaves 41,195 comparisons at 1,391 genes and a difference of +.226 [.179, .273].

[Contact directions](results/mutant_directions.tsv) · [All comparisons](results/mutant_response.tsv) · [Exact reranking and intervals](../../synthesis/logs/shared.log). Each contact choice uses three Hi-C libraries averaged within genotype and age. This selection requires concordance across those libraries’ group means. It cannot test whether the contact frequency itself is unchanged or whether an individual cell carries both the DNA and contact configuration.


---

# Study - Gene Contacts - Chemistry Check

<!-- investigations/gene_contacts/chemistry_check.md -->
# Another chemistry detects the increase in total modified CG

**The local increase that helps explain the 5hmCG result is also visible in EM-seq.** I made this [prediction before the comparison](chemistry_check_plan.md), after inspecting the [5 kb result](scale.md) in evoC and other data from the EM-seq and WGBS studies. I kept both sets of ranks fixed. The top 584 genes have the highest mean H3K27ac in a normal P20 granule reference. Within each gene, high and low refer to the two extreme fifths of 5 kb positions by that same signal.

I asked whether the **mutant-minus-control difference in total modified CG is larger in the high positions**. Neither new comparison separates 5hmCG from 5mCG. They cannot verify the two forms individually or their ratio, even when they agree on the total.

## Compare all eight adult pools at the same CGs

The [deep EM archive](../em_strands/methods.md) contains a random 0.5% sample of the earlier eligible sequence grid and a sample enriched for normal developmental changes. I used the random selection first. Keep each CpG with both strands observed in all eight EM samples and the original common evoC support. A gene needs sampled CpGs at both ends of its local H3K27ac ranking. Give those CpGs equal weight in each tail, and then each gene equal weight. This changes the weights and the subset from the original 5 kb calculation. The evoC comparator below uses exactly the same CpGs as EM.

| P20 rank, paired positions | Genes | CGs high / low | High change | Low change | High − low [95% over chromosomes] |
|---|---:|---:|---:|---:|---:|
| Top, EM-seq | 147/584 | 317 / 304 | +4.34 | −1.29 | **+5.63 [3.81, 7.46]** |
| Top, evoC | 147/584 | 317 / 304 | +4.75 | −1.89 | **+6.65 [4.80, 8.50]** |
| Rest, EM-seq | 416/2,338 | 852 / 763 | +0.22 | −0.98 | +1.20 [0.47, 1.94] |
| Rest, evoC | 416/2,338 | 852 / 763 | +0.45 | −0.94 | +1.39 [0.42, 2.36] |

The top group's EM change exceeds the remaining genes’ by +4.43 points [2.38, 6.48]. The EM minus evoC difference in the top group's high-minus-low contrast is −1.02 [−2.49, +0.46]. Each bracket in this paragraph uses chromosome omissions. The observation is clearer for direction than magnitude.

All four EM pool contrasts in the top group are positive, ranging from +5.34 to +6.33 points. A separate t interval over these four sex-by-batch differences is [4.88, 6.38] around their mean of +5.63. **The two assays use all the same 24 adult donors.** To compare separate donors, male EM gives +5.86 and female evoC +6.77. Female EM gives +5.41 and male evoC +6.52. Each of these uses only two pools per genotype. Reversing assignments reuses the samples. [All genomic estimates](results/chemistry_check.tsv) · [Four individual pool contrasts](results/chemistry_pools.tsv) · [Sample links](../cohorts/results/deep_EM_evoC.tsv).

The direction persists when requiring three observations per strand in each EM library (+5.39 at 137 genes), weighting strands by depth (+5.57), or allowing a different set of genes in each arm and weighting each CpG equally (+5.92 in EM and +6.28 in evoC). The P21 ranking gives +2.79 in EM and +3.91 in evoC in 99 genes with both arms. In the separate targeted sample of the developmental extremes, 240 top P20 genes have both arms and give +9.30 and +9.28. Selection uses the control age contrast and the two samples can overlap. The larger estimate is specific to those positions.

## Four pilot mice

I also applied the prediction to [the pilot Bismark files](../../results/core/wgbs_samples.tsv) from four individual male mice. Each mouse later contributed one third of a deep pool. I used the two contrasts defined by those pool batches, then the other two pairings as sensitivities. They reuse the mice. The female evoC comparison uses separate mice. Each row requires coverage of a dyad in both WGBS samples and in both local tails within a gene. WGBS counts both strands together where present.

| Mutant − control | Top genes covered | Shared CGs high / low | WGBS gap [genomic interval] | evoC gap | Female-only evoC gap |
|---|---:|---:|---:|---:|---:|
| 3391 − 3139 | 580 | 21,581 / 21,057 | +2.86 [1.50, 4.22] | +5.09 | +5.26 |
| 3201 − 3200 | 463 | 4,750 / 4,899 | +3.59 [0.82, 6.36] | +5.51 | +5.64 |
| 3201 − 3139 | 495 | 5,948 / 5,921 | +2.96 [0.77, 5.16] | +5.19 | +5.05 |
| 3391 − 3200 | 578 | 17,265 / 17,195 | +3.65 [2.38, 4.93] | +4.64 | +4.94 |

In the first pair, WGBS is 2.23 points below evoC [−3.54, −0.93]. Even the two deep male pools containing those mice differ by +4.82. The second pair is less precise. Matching only calls on the same strand gives +2.52 and +3.06 in those two pairs. All four mice together cover both tails of just 204 genes at common dyads (+8.45 [3.88, 13.02]). Requiring a shared strand across all four leaves 84 genes and +1.57 [−6.21, 9.35]. For the second P21 ranking one original pair gives a top-minus-rest estimate of −0.71 [−4.24, 2.82]. Small differences in protection efficiency, site representation and the contributions of individual animals are plausible. No interval over genomic locations measures variation between independent pilot cohorts.

## What was checked

The [extraction](code/chemistry_sites.py) starts from the [earlier exact CpG grid](../discordance/code/same_gene.py), [frozen weights](results/scale_weights.parquet), [pilot strand counts](../direction/strands.py) and [original zip payloads](../../verification/check.py). The four WGBS rows in the stored panel are in the order 3139, 3200, 3391 and 3201 in the analysis. The sample names govern. A zero-based reference cytosine at p maps to Bismark positions p+1 and p+2. At each CpG I cross-checked the pilot count sums and confirmed that the complete per-bin evoC measurements reproduce the 5 kb observations. Among 1,685,102 common CpGs in either set of extremes, 511,140 have at least one pilot per genotype. Another selection identifies 28,680 in the EM panel, including 5,900 with the random indicator. The union contains 531,775. [Numerical panel](results/chemistry_sites.parquet) · [Coverage](results/chemistry_coverage.tsv) · [Inputs](results/chemistry_sources.tsv).

The [comparisons](code/chemistry_contrasts.py) average the two observed EM strand fractions within a CpG, with a depth-weighted sensitivity. For the evoC dyad use all modified observations divided by all usable reads. For the WGBS strand check, average only strand fractions observed in all mice in a comparison. The [pool table](code/chemistry_pools.py) uses a nominal 95% t interval with 3 degrees of freedom. For the genomic intervals use the 19 autosomes as omission units, with selection fixed and weights renormalized. No group fell below the minimum support stated in the plan.

The [independent calculation](../../synthesis/code/verify_chemistry.py) reads both original strand archives and separately selects and aggregates the tails. It checks 144 matched estimates and their genomic intervals. In its source-data mode I also recovered every retained pilot count from the four Bismark coverage files. [Source check](../../synthesis/logs/chemistry_source.log) · [Extraction](logs/same_bases.log) · [Calculation](logs/other_chemistry.log) · [Pool estimates](logs/chemistry_pools.log).

A downloaded copy suffices for `python -B synthesis/code/verify_chemistry.py` from `research/`. To rerun collection from earlier retained matrices use a private research copy, [the S10 inputs](methods.md#rebuild-the-analysis), [pilot WGBS and sequence grids](../direction/reproduce.md) and these commands from the EC2 workspace root.

~~~bash
source research/code/activate.sh
cd research/investigations/gene_contacts
bash code/run.sh new_sites code/chemistry_sites.py
bash code/run.sh new_measurements code/chemistry_contrasts.py
bash code/run.sh new_pools code/chemistry_pools.py
cd ../../synthesis
bash code/run.sh new_counts_check code/verify_chemistry.py --raw-wgbs
~~~

Only the first and last commands that run Python in this sequence require larger external materials. The result increases confidence in the regional **total** response. It does not supply a second Bap1-mutant cohort or independent measurement of the hydroxymethylated share.
