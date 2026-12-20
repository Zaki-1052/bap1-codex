# Study - NSD Check - Overview

<!-- investigations/nsd_check/README.md -->
# Can the cortical NSD1 study identify the same sensitive regions?

**The two merged CG tracks cannot establish which cerebellar regions depend on NSD1.** They preserve a coarse signal at individual cytosines. They omit the per-animal read counts needed for [Hamagami et al.'s published regional method](https://pmc.ncbi.nlm.nih.gov/articles/PMC10230755/). The original design compares three control with three Nestin-Cre Nsd1 cKO mice in bulk eight-week cortex. These data come from a different tissue and perturbation. A strong score association could motivate a count-based test. It could not by itself explain Bap1 loss.

[Question](../inside_genes/predictions.md#next-site-level-comparisons) · [Plan before overlays](plan.md) · [Methods and rerun](methods.md) · [Original track manifest](../inside_genes/results/nsd_cg_download.tsv)

## What is stored?

Across all chromosomes, the 41,680,393 control and 41,583,921 cKO entries have **exactly 17 distinct values per track**. Every interval covers one base. Every autosomal entry lies on the C or G of an mm9 CpG. Of 20,364,700 reference autosomal dyads, 19,617,458 controls and 19,535,242 cKO have both strands encoded. The two strand scores differ at 14,571,278 and 14,567,050 of these, respectively. Even small differences in sample composition can change the score. Unequal scores do not identify biological asymmetry.

A simple model reproduces all 17 values to within 0.00000006. Suppose one to three samples contribute. Each gives either zero or a sample-specific value near 0.988, consistent with subtracting a nonconversion fraction from one. Average the contributors. For instance a positive sample and a zero give a score near 0.494. With a second zero that falls to 0.329. This explains distinct half and third modes and contradicts always dividing binary samples by three. On chrY, where each group contains one male, a single positive component alone accounts for 12,003 of 16,204 positive control entries and 12,006 of 16,094 positive cKO entries. Other codes also occur there. This check supports a sample interpretation without identifying contributors from the final file.

| Inferred contributors to an autosomal score | Control bases | cKO bases |
|---|---:|---:|
| One, positive score | 1,197,433 | 1,358,476 |
| Two, positive score | 6,002,790 | 6,329,179 |
| Three, positive score | 24,251,066 | 23,492,956 |
| Unknown, explicit zero | 8,391,214 | 8,571,519 |
| All stored | 39,842,503 | 39,752,130 |

The data do not identify the underlying rule for binary values. The group with more one- and two-contributor positives also has more explicit zero entries. Keeping dyads present on both strands in both tracks cannot ensure comparable sample coverage. This limitation applies to using the public BigWigs for a new analysis. It does not show that the paper's reported regional comparisons used these scores.

[Observed levels and fitted model](results/encoding.tsv) · [Every chromosome](results/distribution.tsv) · [Coordinate audit](results/audit.tsv) · [Support counts](results/support_codes.tsv)

## What do the deposited scores do at the nominated regions?

I used the [previous 500 bp windows](../acquisition/activation.md) and the [disjoint chromatin groups](../regulatory_dna/README.md). Of 1,019,291 dyads across the full panel, 1,018,876 had reciprocal coordinates and identical 8-base context. Both tracks covered both strands at 987,219. Below, every original lab dyad in a window must pass both tests. Numbers use the first control assignment. The units are **100 × mean deposited score**, with equal weight per strand, dyad and then window. Brackets give 95% chromosome jackknife intervals conditional on the two tracks. These scores cannot be interpreted as methylation percentages or tested as replicate-level data.

| Selection | Complete / nominated windows | Control | cKO | Change [spatial interval] | Lower / equal / higher |
|---|---:|---:|---:|---:|---:|
| Normal gain | 74,104 / 83,834 | 40.92 | 39.29 | −1.62 [−1.73, −1.52] | 39,453 / 186 / 34,465 |
| Normal loss | 14,953 / 16,318 | 45.93 | 47.85 | +1.91 [+1.80, +2.03] | 6,336 / 21 / 8,596 |
| Gain, joint H3K4me3 and RING1B increase only (KR) | 2,649 / 3,138 | 29.06 | 26.42 | −2.64 [−3.13, −2.14] | 1,512 / 23 / 1,114 |
| Gain, H3K27ac loss only (Ac) | 6,341 / 7,037 | 40.64 | 39.36 | −1.28 [−1.74, −0.82] | 3,336 / 21 / 2,984 |
| Gain, neither increase and no H3K27ac loss | 49,494 / 55,818 | 42.55 | 40.99 | −1.56 [−1.70, −1.43] | 26,191 / 85 / 23,218 |

Normal gain and loss refer to cerebellar maturation. We lack an independent cortical age comparison in these tracks. “Only” separates the two predictions by excluding the 121 windows meeting both rules. Individual marks can change outside either screen. The gain-minus-loss contrast of changes is −3.54 [−3.68, −3.40]. It ranges from −3.66 to −3.54 across four overlapping control assignments. This supports investigating a relationship with normal maturation. The more specific comparison is weaker.

| KR minus Ac, first assignment | KR / Ac windows retained | Difference of changes [spatial interval] |
|---|---:|---:|
| Original complete windows | 2,649 / 6,341 | −1.36 [−2.08, −0.63] |
| Match P12 and adult control total modified CG | 2,648 / 6,337 | −1.33 [−2.10, −0.56] |
| Also match GC and number of measured CpGs | 2,213 / 4,934 | −1.00 [−1.93, −0.07] |
| Existing calibrated weights, F assignment | 2,563 / 5,440 | −0.64 [−1.70, +0.42] |
| Existing calibrated weights, M assignment | 2,540 / 5,477 | −0.69 [−1.71, +0.34] |

The calibrated analysis originally matched both normal total and 5hmCG. After restriction, about 86% of KR and 88% of Ac weight remain in the first assignment. The cortical control scores still differ by 4.5–4.6 units. All eight calibrated comparisons range from −0.81 to −0.54 and all their spatial intervals include zero. Allowing three or more shared dyads instead retains over 99% of both weights in the first assignment, giving −0.85 and −0.84. The repeated assignments do not supply independent cortical animals. Differences across adjustments can reflect changes in which sites remain.

### Why leave the biological question open?

* On the two strands separately the original KR-minus-Ac differences are −0.98 and −1.74. Replacing all three positive constants by one gives −1.37 for the combined comparison. The precise offset near 0.012 matters little here.
* The inferred number of contributors does matter. Among KR windows the fraction of strand scores that are positive with only one or two inferred contributors falls from 11.52% to 11.31%. In Ac it rises from 13.53% to 14.54%. This measure also depends on the observed signal itself. It cannot separate changes in depth from changes in protection.
* As a stress test, define a complete binary average over three samples at every strand entry. Fill unidentified sample calls with zero throughout. Then the KR-minus-Ac contrast becomes −1.17. At the opposite extreme, take each explicit zero to represent just one contributing zero and fill every missing call with one throughout. The contrast becomes +0.36. These are extreme common rules for completing an unknown binary score, with no claim that either describes the experiment.

**Decision.** Do not select NSD1-sensitive CpGs or assign a preferential NSD1 requirement to KR from these files. Recovery of C and T counts per animal at the matched sites, or verified region-level data on these exact windows, would permit a direct comparison. Even that would still measure bulk cortex. The earlier within-gene prediction conditional on true cortical NSD1 sensitivity remains unresolved. [Supplement access attempts and next inputs](methods.md#source-and-interpretation).

[Coverage](results/support.tsv) · [All windows](results/windows.parquet) · [Group distributions](results/groups.tsv) · [Direct contrasts](results/contrasts.tsv) · [Effective sizes and group means](results/arms.tsv) · [Independent calculations](logs/verify.log). Direct queries of both original tracks agreed in 274 windows. Independent stratum means recovered the three uncalibrated contrasts above.


---

# Study - NSD Check - Methods

<!-- investigations/nsd_check/methods.md -->
# Audit and reproduction

[Findings](README.md) · [Plan](plan.md) · [Proposed hypothesis entry](hypothesis.md)

## Source and interpretation

[Hamagami et al., Molecular Cell, Fig. 5 and STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10230755/) (2023, [DOI](https://doi.org/10.1016/j.molcel.2023.04.001), PMID 37098340) studied whole cerebral cortex. Figure 5 places the ChIP analyses at two weeks and DNA at eight weeks. The authors report subtle broad CG effects, with 7,447 hypomethylated and 3,295 hypermethylated regions in the cKO. They report enrichment at regions gaining methylation in development. They discuss possible residual activity after conditional deletion. Their adult DMR definition and cell populations differ from the lab's normal-gain cerebellar windows. WGBS does not resolve 5mCG and 5hmCG separately. Changes in the mixture of cells can also change bulk signal.

[GSE212845](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212845) lists six animals. [GSM6556615–17 and GSM6556618–20](../inside_genes/results/nsd_inventory.tsv) are Nsd1 floxed controls and Nestin-Cre cKO, respectively, male then two females per group. The only processed CG summaries are [two series-level tracks](../inside_genes/results/nsd_cg_download.tsv) with three replicates merged per group. One sentence about human ChIP in the sample records conflicts with this WGBS description. The paper, WGBS documentation, organism, assembly field and mouse sequence check establish the reference for the CG data. The superseries also links [a separate DNMT3A article](https://doi.org/10.1016/j.celrep.2023.113411). Its perturbation is outside this test.

The published whole-genome bisulfite analysis trims, maps to mm9, deduplicates and calls methylation with BS-Seeker2. Within each biological replicate, read counts from split sequencing runs are combined. The regional fraction uses the summed C count divided by summed C plus T counts. The authors subtract lambda nonconversion per sample, floor at zero, and report averaging biological replicates. The public sample descriptions also describe a conversion-corrected BigWig. They do not explain how a base in the merged account becomes binary, the thresholds used or the base-specific treatment of absent observations.

To see the identifiability problem, imagine two covered cytosines per mouse. One has only protected reads, the other only converted reads. Assign depths of nine and one. Swap the depths. The individual base fractions are unchanged, while the pooled fraction falls from 90% to 10% before correction. Either operation could occur in either group. Even exact per-base fractions in all animals would be insufficient for that regional estimator without depths.

[Publisher and PMC probes](logs/supplements.log) returned HTTP 403 and HTML respectively for the candidate S3 and S4 workbooks. [Europe PMC](logs/europe.log) reports that the article is outside the open-access set for its supplementary file service. The manuscript XML identifies the table topics, with regional methylation in S4. I did not verify the columns or genomic scales of the actual workbook. No claim that these tables would resolve the missing data.

## Computation

1. [Audit](audit.py) uses exact BigWig intervals. It checks that starts are ordered, every interval is one base, every autosomal coordinate is the C or G of a reference CpG, no observed level falls outside the chr19 set, and the number of entries agrees with each header. It checks two stretches per autosome against direct values including NaNs. There are 17 candidate codes. One is zero. Each other code is the sum of a nonempty subset of the three constants divided by an integer from the subset size to three. The constants are estimated as three times the three lowest positive chr19 levels. The [lookup](results/encoding.tsv) reports floating point errors, including close values at the upper end. The [second implementation](verify.py) starts from singleton levels near one. “Contributors” is the fitted denominator, with 0 a sentinel for unknown at score zero. Labels a, b and c follow increasing value **within** each genotype. The same letter cannot pair animals across groups. Missing positions use byte 255, separate from zero. A model fitting the values cannot identify the software operation or read depth.
2. [Overlay](overlay.py) uses exact [mm9 dyad positions](../ring_dna/mm9.py), [reciprocal 2 bp transfer](../ring_dna/lift.R), and [identical oriented NNNCGNNN sequence](../sequence/cross_assembly.py). A dyad belongs to the mm10 window containing its plus C. On inverted chains the two mm9 strand values exchange roles before comparison. The panel and original counts come from [acquisition](../acquisition/panel.py). A retained dyad has both bases encoded in both tracks, including zeros. Each dyad and each strand within a dyad have equal weight in a window. The complete-window rule requires all original lab-panel dyads. The relaxed rule requires at least three and uses the same dyads in both groups. The four overlapping nominations use normal modification gain of ≥20 points or loss of ≥20 points from P12 to adult, rotating the choice of sex-balanced normal controls [as before](../acquisition/trajectory.py). The unanimous selection requires the same direction on all four splits.
3. [Comparison](compare.py) first computes each group's mean 100 × deposited score, the cKO minus control change, and the direct difference in those changes. The [original chromatin screens](../acquisition/activation.md) require >0.5 absolute log₂ change in the specified direction and ≥10 fragments. KR requires both H3K4me3 and RING1B increases without the acetylation loss. Ac requires H3K27ac loss without the joint increase. Background has neither increase and no H3K27ac loss. The two inclusive groups, intersection and all windows appear in [groups.tsv](results/groups.tsv). No NSD1 control score enters any match. A control score would also appear in the change being measured.
4. Within each set of 5-point bins of both normal DNA endpoints, assign the same mass to each arm, equal to the smaller arm's stratum count, spread equally over each arm's windows in that stratum. The second model adds GC in bins of 5 percentage points and measured CpG counts 5–6, 7–9, 10–14 and ≥15. Unanimous uses average normal control endpoints. A separate sensitivity applies the [previously fitted core weights](../regulatory_dna/methods.md) and renormalizes within each arm after restricting to retained windows. F and M index the earlier test assignments. The track observations are identical for both. Weight restrictions can alter balance. Intervals condition on the selected regions, aggregate tracks and fixed weights. The delete-one-autosome jackknife renormalizes within each arm, computes the variance as 18/19 times the sum of squared differences from the omission mean, then uses a two-sided t multiplier on 18 degrees of freedom. [Contrasts](results/contrasts.tsv) and [arm estimates](results/arms.tsv) include leave-one-out ranges. These intervals describe spatial sensitivity alone.
5. All score-like columns in summary tables use a 0–100 scale before subtraction. In [windows.parquet](results/windows.parquet) deposited and reconstructed scores are instead on 0–1. Normal DNA uses percent throughout. “Binary” sets the three positive constants to one and retains the estimated denominator. “Partial” and “known_three” are fractions of strand entries with a positive score and an inferred denominator below three and equal to three respectively. They add to “positive”. For a positive code with k positive contributors and denominator d, bounds on the average over three hypothetical binary calls are k/3 to (k + 3 − d)/3. For explicit zero use 0 to 2/3 because at least one zero is represented. Take lower minus upper for a lower bound on a difference, reversing the choices for its upper bound. These are adverse missingness scenarios on a binary score. They do not bound the measured biological change. Complete windows can still have unknown contributors.
6. [Verification](verify.py) repeats the primary estimates using independent group counts and stratum means. It queries both original tracks via per-dyad values on a sample of complete, incomplete, reversed and unmappable windows, seed 1827. See the [coordinates checked](results/verification.tsv).

## Reproduction

Use the [workspace environment](../../code/activate.sh). The [series download](../inside_genes/nsd_get.py) takes argument CG using the [size manifest](../inside_genes/results/nsd_sizes.tsv). Restore the [reference dyads](../ring_dna/methods.md), [sequence grid and cross-assembly checks](../sequence/reproduce.md), [acquisition panel](../acquisition/reproduce.md), and [matching weights](../regulatory_dna/methods.md) if absent. These steps reuse the authors' data as downloaded by the parent study. The local manuscript is under `work/downloads/literature/PMC10230755.xml`. Run from the workspace root.

~~~bash
bash research/investigations/nsd_check/run.sh audit overlay compare verify
# Optional public availability checks
bash research/investigations/nsd_check/run.sh supplements europe
~~~

The [runner](run.sh) records command, code hash, time and status for each analytical stage. [Execution notes](logs/notes.md) cover the initial probes, diagnostic messages and access failures. [Audit log and package versions](logs/audit.log) · [Overlay log](logs/overlay.log) · [Comparison log](logs/compare.log) · [Verification log](logs/verify.log). The only large derivative is a pair of two-column unsigned-byte code arrays per autosome in `work/retained/nsd_check`, about 77 MiB total, indexed by the existing ordered mm9 CG lists. [Checksums](results/audit.tsv). Regenerate using the audit step.
