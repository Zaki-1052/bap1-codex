# Study - Contacts - K36

<!-- investigations/contacts/k36.md -->
# H3K36me2 marks a strong response, with limits on mechanistic specificity

High H3K36me2 **level** identifies a subset of H2AK119ub gains with large increases in 5mCG + 5hmCG, protected CAC and MeCP2-GST signal. High H3K36me2 **change** gives a different grouping. This difference matters for interpreting both the lab's older gene-level analyses and [the compartment pattern](cg_response.md). Even at sites high for both H3K36me2 level and H2AK119ub gain, PC1 can separate two methylation responses.

The H3K36me2 grouping is informative for finding regions to study. The conditional tests below weaken an inference that H3K36me2 itself accounts for the size of the CAC response.

![H3K36me2 enrichment and H2AK119ub change](figures/k36_context.png)

[PDF](figures/k36_context.pdf) · [SVG](figures/k36_context.svg) · [Plot code](code/plot_context.py) · [All groups](results/k36_grid.tsv) · [25 kb estimates](results/k36_minimal.tsv.gz) · [Measurement definitions](methods.md)

## The two marks identify where the regional response is strong

The first comparison groups 87,797 genomic bins by the difference in H2AK119ub rank between adult mutants and controls and by the mean H3K36me2 rank over both groups. Each library contributes its own genome-wide percentile ranks. Relative gains are therefore measurable even if total chromatin signal changes in the experiment. Absolute abundance is unresolved. The marks come from six versus six H2AK119ub tracks and five versus five primary H3K36me2 tracks. The analysis omits pair 4 because the S8 filename and sample sheet disagree. A sensitivity analysis includes it using the sample-sheet assignment.

The four extreme groups have the following phenotype. The classified sum is 5mCG + 5hmCG, omitting unresolved evoC modifications. EM-seq measures protected cytosines and cannot distinguish 5mC from 5hmC.

| H3K36me2 level | ΔH2AK119ub | Bins | Δ classified sum, pp | Δ protected CAC, pp | Δ GST rank |
|---|---|---:|---:|---:|---:|
| Highest fifth | Highest fifth | 4,928 | +2.34 | +3.27 | +12.52 |
| Highest fifth | Lowest fifth | 2,075 | −0.91 | −1.30 | −3.00 |
| Lowest fifth | Highest fifth | 1,748 | +0.07 | −0.02 | −1.15 |
| Lowest fifth | Lowest fifth | 1,623 | −0.62 | −0.58 | −2.92 |

In the first row, 3,512/4,928 (71.3%, 95% chromosome range 68.8–74.1%) gain more than one point in the classified sum, versus 150/1,748 (8.6%, 7.3–9.9%) in the third. The counts losing more than one point are 87 and 88. For protected CAC, the corresponding gains are 3,612/4,928 (73.3%, 70.7–76.1%) and 133/1,748 (7.6%, 6.2–9.3%), with 100 and 77 losses. The 4,928 bins constitute 5.6% of the full 25 kb cohort.

The high-minus-low ΔH2AK119ub effect on the classified sum is +3.25 points in high H3K36me2 and +0.69 in low H3K36me2. The difference of +2.56 has a library-model interval of +2.34 to +2.78 and a chromosome bootstrap range of +2.37 to +2.78. It persists if H3K36me2 is defined by the control tracks only (+2.59), if fold estimates from log signals replace ranks (+2.58), or if either alternating half of H2AK119ub libraries defines the groups (+2.49 and +2.67). Replacing the H3K36me2 level with the H3K36me2 change gives −0.04 [−0.21, +0.16]. The high- versus low-H3K36me2 interaction in the classified sum is already +0.35 in P12 DNA when groups are defined by adult marks. This is retrospective. I have no matched early H3K36me2 measurement in this analysis.

[Per-library effects](results/k36_grid_models.tsv) · [Library values](results/k36_grid_samples.tsv) · [Alternative definitions](results/k36_effects.tsv) · [Spatial uncertainty and event fractions](results/k36_unadjusted_groups.tsv) · [Code](code/k36_context.py)

## Chemistry and library checks

The initial observation used common-site evoC fractions. Pilot EM and pilot WGBS then gave high-minus-low interactions of +4.44 and +4.34 points at CAC. I specified the expected replication direction before extracting the [recently supplied, deeper EM tracks](results/deep_files.tsv). They support +4.02 points [3.73, 4.30]. Excluding positions within 2 kb of called ATAC peaks leaves +3.60. The corresponding CC contrast is much smaller but positive, +0.068 [0.052, 0.083]. CTC has a clear interaction of +1.76, so the observation extends beyond CA. The pilot WGBS assay gives an interaction of +3.48 in CpG protection. Its high-minus-low H2AK119ub contrast in low H3K36me2 is −0.34 and thus opposite to the small positive result in evoC. Coverage, cohort and chemistry differ. Interpret relative CAC and classified CG patterns separately from the absolute shifts.

The two combined EM tracks lack replicate values. I therefore made a separate measurement at 3,225 genes ≥50 kb with no overlap with another coding gene, good deep EM assay coverage, no listed blacklisted interval, and ≥10 common evoC CpGs. After ranking the marks in the eligible gene set, the four extreme groups contain 183, 66, 64 and 88 genes in the order in the table. The per-library **CA** contrast of contrasts is +1.315 points [1.277, 1.353]. All four mutant libraries exceed all four controls, including both female mutants. Adjusting the gene estimates for λ gives +1.322. The interaction in CC + CT together is smaller at +0.220 points, and subtracting that measurement from CA leaves +1.095. These contrasts concern the same deep EM libraries represented by the group tracks. Their individual read counts are available for CA at genes. The individual deeper CAC counts at 25 kb were unavailable here.

The pilots reuse the same four male animals, with [all four assigned to the adult evoC pools](../cohorts/README.md). Adult evoC batch 2 and the H3K36 experiment also share the same 12 mouse tags. The [non-CG study](../noncg/technical.md) documents coverage, control-specific biases, assay overlap and the sensitivity of average CH results to conversion assumptions. Its [group-track check](../noncg/results/combined_identity.tsv) shows strong gene-level agreement with deep EM, though aggregation methods differ. The agreement across chemistries is useful for interpreting the regional pattern. It does not supply new animal-level precision.

[All gene sensitivity comparisons](results/gene_context_contrasts.tsv) · [Per-library CA](results/gene_context_samples.tsv) · [Alternate normalizations](results/gene_context_others.tsv) · [Genes and groups](results/gene_context_5.tsv.gz) · [Gene code](code/gene_context.py) · [25 kb extraction](code/deep_em.py)

## The compartment distinction persists inside the strong-response group

In the 4,928 high-H3K36me2, high-ΔH2AK119ub bins, the lowest and highest ΔPC1 fifths have similar mean H2AK119ub shifts (+13.68 and +13.37 percentile points). Their nuclear RNA changes differ substantially (mean local log₂ CPM changes −0.57 and +0.07). The table uses the same global ΔPC1 fifths used for [the primary comparison](cg_response.md).

| PC1 shift | Bins | Δ5mCG | Δ5hmCG | Δ classified sum | Δ protected CAC | Δ GST rank |
|---|---:|---:|---:|---:|---:|---:|
| Toward B | 1,385 | +4.95 | −2.18 | +2.77 | +3.35 | +13.34 |
| Toward A | 1,354 | +0.35 | +1.13 | +1.48 | +2.87 | +11.48 |

For 5hmCG, 840/1,385 bins lose more than a point in the first row while 57 gain more than a point. In the second row, 693/1,354 gain and 55 lose more than a point. The 5hmCG difference is +3.31 [3.11, 3.50] between rows, with the classified sum lower by 1.29 [1.15, 1.44] in the second. Away from ATAC peaks, the classified sum rises +1.89 versus +1.45, while CAC rises about +2.59 in each group. The GST reagent signal rises strongly in both groups. That last observation makes 5mCG alone an incomplete guide to GST signal and agrees with the [independent GST analysis](../noncg/README.md). Relative readout on a binding reagent and in vivo MeCP2 occupancy are different quantities.

[All 125 combinations](results/k36_three.tsv) · [Distribution by group](results/k36_prevalence.tsv) · [Library intervals](results/k36_three_library.tsv) · [Library means](results/k36_three_samples.tsv.gz) · [Four batch-by-sex differences](results/k36_plot_paired.tsv)

## Why a large raw contrast cannot establish a specific interaction

H3K36me2 and H2AK119ub levels are strongly associated (ρ = 0.832), even though their genotype changes have a smaller correlation of 0.292. The high and low H3K36me2 groups differ in baseline DNA modification, chromatin and RNA. Within the high-ΔH2AK119ub fifth alone, mean control CAC protection is about 9.50% in the high-H3K36me2 group and 3.09% in the low group. Greater absolute variation can come with higher initial signal.

I attempted to balance all four extreme groups simultaneously. I required the same mean and second moment of ΔH2AK119ub in both high-ΔH2AK119ub groups and likewise for low, analogous constraints for H3K36me2 level, and equal means for the remaining covariates. At the extreme fifths, one arm had an effective sample size of only 26 even with sequence, PC1 and H2AK119ub-level controls. I could not find valid weights after adding more chromatin covariates. This limits inference at the very extremes. I also specified a less extreme comparison using thirds.

| Contrast of contrasts, thirds | 5mCG + 5hmCG, pp | Protected CAC, pp | Effective bins per arm |
|---|---:|---:|---:|
| Unadjusted | +1.71 [1.59, 1.83] | +2.55 [2.37, 2.73] | See [counts](results/k36_unadjusted_groups.tsv) |
| Match sequence, chromosome, PC1 and H2AK119ub | +0.59 [0.28, 0.87] | +0.46 [0.28, 0.62] | 501–1,341 |
| Also match other mark levels, RNA levels and early control DNA | +0.60 [0.31, 0.91] | +0.15 [−0.16, 0.45] | 281–512 |
| Also match changes in marks, activity, compartment and RNA | +0.59 [0.27, 0.90] | +0.02 [−0.30, 0.32] | 186–277 |
| Also match second moments of selected features | +0.28 [−0.16, 0.69] | −0.13 [−0.48, 0.18] | 102–134 |

Intervals here are chromosome bootstrap ranges conditional on the fitted weights. Different rows compare different populations. The fourth row compares mean H3K36me2 ranks of 72.46 versus 28.64 at matched H2AK119ub levels of 58.45 and matched shifts of +5.67 and −7.14 within each H3K36me2 group. Matching additional adult control DNA from the opposite batch gives residual classified-sum estimates of +0.10 and +0.49 across batches, with a wide chromosome range in each case. Using only the control H3K36me2 track levels gives +0.33 and +0.62. A residual effect on the classified sum remains plausible. There is little evidence for a specific CAC interaction of the original magnitude under these tests.

Models tell a similar story. Adding ΔH2AK119ub × H3K36me2 level to an additive model with selected quadratic terms improves held-out Q² by +0.0125 for the classified sum and +0.0377 for protected CAC. After competing interactions of ΔH2AK119ub with sequence, PC1, chromatin, RNA and early DNA enter, adding this same term gives +0.00049 and −0.00004. Shared information can leave small last-added increments even if a variable is biologically important. Some of the covariates could be outcomes of the same mechanism. Neither model isolates a causal interaction.

[Joint balance diagnostics](results/k36_balance_checks.tsv.gz) · [Overlap and failed attempts](results/k36_balance_support.tsv) · [All matched contrasts](results/k36_balance_effects.tsv) · [Weighting code](code/k36_balance.py) · [All tested interactions](results/k36_interaction_tests.tsv) · [Models](results/k36_interaction_models.tsv) · [Rank correlations](results/k36_correlations.tsv)

## Changes in the two marks can reverse their importance across contexts

With the full RNA controls and a few quadratic terms, adding ΔH2AK119ub last helps predict the classified sum by +0.0349 compared with +0.0023 for ΔH3K36me2. In the 1,366 H3K27me3-marked [A-to-B bins](development.md), the increments reverse, +0.0020 [−0.0011, +0.0049] versus +0.0418 [0.0198, 0.0659]. Adding the sixth H3K36me2 pair gives +0.0022 versus +0.0425 in this subset. H3K36me2 was measured less precisely by one simple criterion. After common conditioning on sequence, other marks, PC1 and RNA, independent-error estimates of the reliable fraction of remaining variance are 0.68 for ΔH3K36me2 versus 0.83 for ΔH2AK119ub. Adjusting the variance matrix for that difference retains the reversal. This correction assumes independent errors across libraries and marks. It cannot remove shared bias.

[Context-specific increments](results/joint_marks_improvement.tsv) · [Absolute fits](results/joint_marks_models.tsv) · [Error sensitivity](results/joint_marks_precision.tsv) · [Code](code/joint_marks.py)

## A narrower interpretation of the laboratory's previous model

I reproduced the six coefficients in Biomodal Section 41, including the H2AK119ub odds ratio of 10.29 for a significant rise in gene-body 5mCG. Its complete-case cohort is only 483/20,915 genes, including 227 of 7,513 called gains. Section 39 keeps significant H3K36me2 peaks before assigning the nearest-to-TSS peak to a gene. Only 2,178 genes have a nonmissing H3K36me2 estimate and all of those pass its significance cutoff. The fitted odds ratios apply to a selected subset, use changes in marks, and address a thresholded 5mCG outcome. The H3K36me3 estimate of 1.00 has a model interval of 0.46 to 2.19. This does not exclude contributions from DNMT3B or SETD2.

I reproduced every pathway assignment as written. The rule counts 5,498/7,513 genes as unexplained. Of those, **5,321** lack an estimate for at least one of H2AK119ub, H3K36me2 or H3K36me3 and **1,465** lack all three. Some missing estimates correspond to filtered-out nonsignificant peaks. The rule also uses a fixed order for overlapping categories. These are descriptive classes defined by which gains were called. They cannot estimate enzyme-specific contributions or imply that the remaining genes have a deficit in TET activity.

[Source estimates](source/extended_logistic_regression_6mark.tsv) · [Reproduction](results/legacy_6mark.tsv) · [Coverage and pathway counts](results/legacy_6mark_support.tsv) · [Source paths and hashes](results/legacy_marks_files.tsv) · [Code](code/legacy_marks.py)

A biochemical interaction is plausible. [Wapenaar et al.](https://link.springer.com/article/10.1038/s44319-024-00306-3) found that H2AK119ub could promote DNMT3A1 binding to nucleosomes while H3K36me2 stimulated activity in their assay. [Hamagami et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10230755/) linked NSD1, H3K36me2, genome topology, DNMT3A and mCA in cortex. The present bulk data do not measure DNMT occupancy, catalysis, oxidation flux or the modifications on a single nucleosome. The sharply attenuated CAC interaction after matching favors treating the two-mark combination as a **regional signature** until a more discriminating experiment is available. [Literature](reading.md) · [What was planned and what arose later](plan.md)


---

# Study - Contacts - Hi-C Methods

<!-- investigations/contacts/hic_methods.md -->
# Contact and compartment methods

[Overview](README.md) · [Predictive, RNA and DNA methods](methods.md) · [Historical analyses](audit.md) · [References](reading.md)

## Files and checks

[raw_maps.py](code/raw_maps.py) accesses twelve [5 kb Cooler matrices](results/map_files.tsv) in HDF5. It validates the schema, symmetric upper triangle, lengths, order, count type and matrix totals. It retains autosomal cis diagonals through 416 offsets (2.08 Mb). Each library remains distinct. The P13 sources carry “merged” in filenames. That refers to files at the labeled replicate level here. The retained [map totals](results/map_depth.tsv) range from 385 to 612 million pairs, including non-autosomal contigs in this depth check.

I summed raw short diagonals at known loop windows and compared with the native Juicer-derived 3 × 3 windows used in [the source loop analysis](code/loops.R). Across 36 age × replicate × resolution strata, 96.2–97.8% of extractable integer sums are identical. The mean absolute difference is 0.023–0.042 pairs per window and every count correlation exceeds 0.99999. I also subtracted the across-library mean log(1 + count) for each loop to test sample identity. Correlations of like-labeled libraries across formats are ≥0.99993, compared with ≤0.486 for every other pairing. The small count differences remain unexplained. I retain the original Juicer window files for reproducing the lab estimates and the observed Cooler counts for new analyses. [Comparisons](results/cooler_juicer.tsv) · [Permutation of library identities](results/cooler_juicer_sample_identity.tsv)

## Cis contact normalization

[contact_data.py](code/contact_data.py) restricts each 5 kb bin to the intersection of the six libraries at that age. For all normalizations a bin must be clean and have positive depth between 0.2 and 4 times the chromosome median in each library. Depth sums cis counts ≥20 kb with that bin at either end. Three versions are retained.

| Code | Per-pixel transform before distance scaling |
|---|---|
| raw | Observed counts |
| vc | Divide by both bins' depth relative to the chromosome median |
| ice | Divide by both native hictk cis ICE weights, requiring positive finite values |

I ran [hictk 2.2.0](logs/ice-copy.log) on temporary copies of the files. The program can open even a stdout-only input in writable mode. No lab files were changed. The two nearest diagonals are ignored by ICE, with tolerance 10⁻⁵. I checked the weight convention directly on three chromosomes for each library. Dividing by the reported weights reduced the coefficient of variation in cis marginals to <3 × 10⁻⁶ and multiplying increased it. The **100 kb trans** Cooler files below instead store multiplicative weights. [Verification](results/ice_marginals.tsv) · [ICE diagnostics](results/ice_diagnostics.tsv)

For every library, chromosome and offset the expected value is the arithmetic mean transformed count across all usable pairs, including implicit zeroes. A promoter contact is the observed/expected value at the corresponding 5 kb pixel or the mean of the nine 3 × 3 observed/expected values, with each pixel divided by the expected value at its own distance. Both definitions require complete valid 3 × 3 bins. I checked expected and both window types with a direct per-pixel calculation on sampled positions in every library and chromosome.

## Promoter tests

[prepare.py](code/prepare.py) starts from the common ABC Neighborhoods element and gene sets, verifies each activity calculation and exact agreement of identifiers and coordinates between genotypes, and matches genes to GENCODE vM25 and workbook RNA. I kept the original ABC TSS convention for this analysis. It uses the BED start on the plus strand and BED end on the minus strand. The [direct gene-start analysis](code/switch_genes.py) uses the transcribed base (end − 1 on minus). The [cohort](results/gene_flow.tsv) requires an unambiguous symbol, exact gene coordinates, autosomal coding annotation, adult baseMean ≥20, a clean TSS ±7.5 kb and no Cre-region gene overlap.

The candidate center is the integer midpoint, assigned to one 5 kb bin. I sum activities if multiple elements share a bin. Distances are differences between TSS and candidate bin indices. The main bands are 4–9, 10–39, 40–200 and 4–200 bins, with the last an overall summary. The main analysis requires at least half the possible contacts and at least one eligible nonpromoter candidate. To address binning at the minimum separation one sensitivity uses 5–199. Other checks require candidates to avoid any annotated transcript start ±2 kb, be labeled intergenic, fall wholly inside the gene, lie at least 5 kb outside it, or lie upstream or downstream relative to the strand. Most restricted models retain the full cohort so absence of candidates remains part of the outcome. See `n_testable` in [the sensitivity table](results/sensitivity_general_full.tsv).

For a target promoter and band, let Aᵢ be the mean activity across genotypes at partner i, ΔAᵢ its change, Cᵢ the mean observed/expected contact across the six samples and ΔCᵢ its change. Set wᵢ = 4 / distance in bin units. The models start with promoter activity and changes, chromatin peak counts and shifts, length, nearby TSS count, local activity within 20 kb and nearby promoter activity by distance band. The regulatory inputs compare the following quantities.

- The linear shift is ΣwᵢΔAᵢ / (ΣwᵢAᵢ + 0.2), with additional features for the total activity, element count, absolute change and strongest positive and negative shifts.
- The contact preference term is ΣwᵢCᵢΔAᵢ / (ΣwᵢAᵢCᵢ + 0.2) minus the linear shift. I also include log₂[(ΣwᵢAᵢCᵢ + 0.2)/(ΣwᵢAᵢ + 0.2)].
- Contact remodeling is ΣwᵢAᵢΔCᵢ / (ΣwᵢAᵢCᵢ + 0.2). The 0.2 term stabilizes weak signals in units of activity at 20 kb.
- Additional backgrounds use counts, original control concentrations and fold estimates for peaks overlapping the gene, the TSS compartment, and weighted contacts with bins lacking any candidate center, split by orientation where indicated. A missing peak contributes zero alongside its separate count. The contact comparisons never fill missing observed/expected pixels with pseudo-observations.

The [orientation analysis](code/orientation.py) uses clean genes ≥50 kb and all separations from 20 kb through 1 Mb at which the complete forward partner is inside the gene. For every such distance both that contact and the mirror contact must be observed. At least three qualifying distances are needed. The stricter version requires neither target window (15 kb for the 3 × 3 version) to contain a candidate midpoint or overlap a transcript start ±2 kb. I averaged distances per gene and library before calculating log₂[(body + 0.2)/(upstream + 0.2)]. This ratio compares directional preferences while partly canceling the promoter's visibility. A promoter's TSS pixel and gene body can participate in many other interactions. [Promoter features](code/features.py) · [Regression](code/prediction.py) · [Genic controls](code/orientation_context.py)

## Comparing equidistant partners

[band25.py](code/band25.py) coarsens cis counts to 25 kb pairs by averaging the valid normalized 5 kb contacts in the corresponding 5 × 5 region. The bins must have at least four of five valid sub-bins in each arm. I normalize at each new distance separately and verify the means using independently iterated submatrices. The main partner comparisons use P13 control cis ICE maps. Additional comparisons use unbalanced counts, P13 mutants and both adult groups. Each eligible focal bin and distance between 100 kb and 2 Mb must have clean measurable partners at the same distance on both sides.

For continuous weighting I define preference p = (Cᵣ − Cₗ) / (Cᵣ + Cₗ + 0.2), using mean contact across the specified trio. The increment over the mean of a pair of molecular measurements Yᵣ and Yₗ is p(Yᵣ − Yₗ)/2. This equals assigning the two partners weights proportional to observed/expected contact plus 0.1. [mirror.py](code/mirror.py) verifies the identity on scalar examples. I average over distances in 100–200, 225–500, 525–1,000 and 1,025–2,000 kb. Regression requires at least half of the distances in each band and includes coverage, average contact magnitude and squared preference as well as the equal-weight partner means. Comparators translate the contact direction along the same diagonal by 250 kb or half a chromosome. An unavailable translated direction is treated as no preference in the continuous model. [mirror_histones.py](code/mirror_histones.py) adds the unweighted average of the 25, 50 and 75 kb flanking measurements at each separation. Histone halves are alternating lists of control and mutant tracks in catalog order. The target mark's average level and genotype difference are excluded from its local model.

[partner_choice.py](code/partner_choice.py) makes no such regression or minimum comparison count requirement. For an individual distance and center it chooses the more contacted side by the raw ratio of the two mean observed/expected values. Exact ties in contact are excluded, including pairs of zeroes. A denominator floor of 10⁻⁷ handles a single zero. A molecular tie contributes 0.5. I average across the two batch assignments, then over eligible distances per center, then over centers. For controls with translated directions I remove tied or missing directions and compare the same subset using the actual direction. The local-excess comparison divides each side's contact +0.2 by the mean contact across the four nearby positions on its diagonal (±25 and ±50 kb) +0.2 and requires at least a 1.5-fold ratio. A consensus domain is the interval between consecutive [control boundaries](results/boundary_files.tsv) containing the midpoint of the bin. Regions past the last boundary or before the first form terminal intervals.

[partner_covariance.py](code/partner_covariance.py) independently enumerates the pairs by distance and checks the twofold counts and mean absolute errors. For center X and preferred and other partners Y and Z, I subtract each variable's weighted mean within chromosome and batch direction and aggregate moments with the same per-center weights. The scaled advantage is [cov(X,Y) − cov(X,Z)] / √[var(X) × (var(Y) + var(Z))/2]. Positive values support stronger concordance without requiring the two partner variances to match. The [histone and non-CG extension](code/partner_chromatin.py) uses the same enumerator with alternate library halves or the deeper and pilot DNA measurements.

## Trans contacts and developmental comparisons

The [replicate 100 kb maps](results/trans_files.tsv) have exactly the same label-specific totals as the 5 kb maps. [trans_contacts.py](code/trans_contacts.py) checks weight attributes and storage conventions before reconstructing the published metric. For the new analysis define contacts to another chromosome as the mean contact to the partner category, divided by the mean across all valid pairs between the two chromosomes. Include zeroes through the denominator. Average the resulting observed/expected value equally over the 18 other autosomes. The log₂ ratio of two partner classes removes multiplicative target visibility. Stable A and B require joint early and adult mean PC1 above +0.25 or below −0.25, respectively, on the shared mask. The [early reference](code/trans_early.py) instead takes the early Hi-C technical mask alone and separates control P12 H3K27ac occurrence or coding TSS window occurrence. It does not require adult PC1. Shared valid weights are 0.2–5 times each library's autosomal median. Ratio terms must be finite and positive before logging. The 100 kb CG analysis averages values from at least three of four eligible 25 kb positions. This is an equal-bin comparison.

[trajectory.py](code/trajectory.py) matches the nearest unmarked control transition on the same chromosome within Euclidean distance 0.15 in the two selecting control PC1 means. Matching allows replacement and repeats within each split. I resample whole chromosomes to keep repeated matches together. The 20 × 20 label enumeration repeats selection for both stages. Single-age tests hold the other stage's labels fixed. [held_subset.py](code/held_subset.py) excludes one sample in each of the four age-by-genotype groups, estimates transitions on the other samples, and evaluates all four means in held-out data. [trans_test.py](code/trans_test.py) averages selecting PC1 values over the selected children of a 100 kb locus before dividing into subgroups. A trans observation contributes once per locus.

The first [RNA analysis](code/age_rna.py) reproduces original gene labels and separately averages over linked loci. Its control split retains all mutants for comparison with the four controls not used to estimate development. The newer [direct TSS comparison](code/switch_genes.py) uses the appropriate four mutant samples corresponding to those four controls, with log₂(normalized count + 1) averaged across libraries. The public metadata support age and sex matching. Litter pairing is unverified. The [gene atlas](code/switch_atlas.py) uses joint size factors over the shared workbook count grids for plotting. Tests of formal RNA significance retain the thresholds and estimates from their indicated source table. [RNA release differences](../rna/REPORT.md)

[Return to the reports](README.md)
