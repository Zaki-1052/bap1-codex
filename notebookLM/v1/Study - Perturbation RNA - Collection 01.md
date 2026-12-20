# Study - Perturbation RNA - Confirmed Fans

<!-- research/investigations/perturbation_rna/CONFIRMED_FANS.md -->
# Completed FANS RNA perturbation analysis

The completed raw FANS analysis supports a small Etv1-related component of the Bap1 RNA phenotype, particularly at P11/P12. The association is stronger than the same-assay Top1/2b perturbation response on the shared measurable gene population. It persists after removing every published selected RNA or long-transcript contact panel. At adult long genes, Etv1 and Bap1 exact intronic response profiles share some total-RNA variation, while their distal/proximal intronic responses remain essentially uncorrelated. Top1/2b has a measurable distal-relative-to-proximal deficit in the matched RNA comparison, unlike the average adult Bap1 response. The Etv1 and Top1/2b control groups differ in their starting intronic position scores, accounting for much of the direct response difference. The control grouping is strongly established by independent sample fingerprints and genome-wide pooled expression reconstruction.

All 26 deposited FANS raw libraries completed verified source processing on 18 December 2026 at 23:35 UTC. STAR unique mapping ranges from 55.45% to 58.26%, and reverse/forward strand-assigned gene-count ratios range from 10.52 to 13.92. Exon-compatible STAR counts, paired whole-body counts and the exact shared reference intronic-decile counts are retained per accession. The staged analysis completed at 23:47 UTC. [Raw QC](results/stages/fans_confirmed/public_alignment_qc.tsv), [body and intronic QC](results/stages/fans_confirmed/body_count_qc.tsv), [confirmed checkpoint](results/fans_confirmed_analysis_complete.json), [complete stage snapshot](results/stages/fans_confirmed/).

## Matched controls and gene effects

The [control identity investigation](CONTROL_IDENTITY.md) established that Etv1 RNA uses numbered controls 1–6 and Top1/2b uses 1, 2, 7, 8, 9, 10. Their two shared controls are the same physical libraries SRR39685817 and SRR39685816. Etv1 gene expression effects reproduce the provisional 6+6 analysis exactly under the confirmed control set. The six-control Top1/2b mixture has stronger agreement with the original reported gene effects than the last-six control labels or all twelve controls. For the 115 mapped originally selected Top1/2b genes with raw body control CPM≥1, the effect correlation with the published results is .934, sign agreement 112/115 and median absolute LFC discrepancy .054. The corresponding alternative smaller fingerprint subset gives r=.926 and last-six metadata subset r=.905, while the full genome-wide pooled coverage identity test distinguishes those alternatives much more clearly. [Published gene effect comparison](results/stages/fans_confirmed/full_body_publisher_agreement.tsv).

| Raw RNA feature | Etv1 genes tested | Etv1 q<.01 LRT / QL | Top1/2b genes tested | Top1/2b q<.01 LRT / QL |
|---|---:|---:|---:|---:|
| Exon-compatible | 12,794 | 381 / 383 | 12,468 | 30 / 27 |
| Whole body | 12,857 | 537 / 457 | 12,463 | 89 / 23 |
| Filtered intronic | 4,962 | 317 / 266 | 4,859 | 47 / 6 |

These different numbers reflect effect size, biological variability, feature definition and test choice. The unselected comparisons below therefore use quantitative gene effects and matched measurement populations. Direct target reductions are Etv1 −1.590 log₂ in body RNA, Top1 −.807 and Top2b −.872 in the Top1/2b KD body RNA. External Brd4 abundance remains close to zero change after either FANS perturbation. Eomes estimates are −.500 body for Etv1 KD (LRT q=.537) and +.242 for Top1/2b KD (q=.873). Exon Eomes responses are −.518 and +.413 respectively. [Candidate effects](results/stages/fans_confirmed/public_candidate_contrasts.tsv).

## Direct same-assay RNA comparisons with Bap1

The same-gene complete-case population is autosomal expressed protein-coding genes with Bap1 baseline ≥10 and both external raw control CPM ≥1. The normal-specificity model includes gene span, Bap1 baseline, both external starting RNA levels, independent Sepp granule-cell state transitions and specificity. Correlations and their direct differences use the same genes, and 5 Mb genomic blocks provide conditional intervals. The raw Etv1 and Top1 effect estimates share the two control libraries. These gene-level intervals describe loci in the fixed measured contrasts. Biological-library comparisons below address the sample-score contrast explicitly.

| RNA feature | Bap1 source | Genes | Etv1 r | Top1/2b r | Direct difference [95% genomic interval] |
|---|---|---:|---:|---:|---:|
| Exon-compatible | Adult exon counts | 7,797 | .028 | −.012 | .040 [−.007,.083] |
| Exon-compatible | Adult Salmon | 7,785 | .029 | −.008 | .037 [−.006,.084] |
| Exon-compatible | P11/P12 Salmon | 7,839 | .057 | −.036 | .093 [.048,.137] |
| Whole body | Adult exon counts | 8,021 | .029 | −.012 | .042 [−.005,.089] |
| Whole body | Adult Salmon | 7,998 | .022 | −.012 | .034 [−.014,.080] |
| Whole body | P11/P12 Salmon | 8,100 | .066 | −.017 | .083 [.036,.129] |
| Filtered intronic | Adult exon counts | 4,198 | .037 | −.010 | .047 [−.009,.110] |
| Filtered intronic | Adult Salmon | 4,201 | .028 | −.010 | .037 [−.023,.094] |
| Filtered intronic | P11/P12 Salmon | 4,267 | .058 | −.018 | .076 [.014,.137] |

The complete-case population differs somewhat across measurement features. The same-assay Etv1-minus-Top1/2b difference is reproducible at the early Bap1 stage, where both perturbation and Bap1 tissue are developmentally nearer in age, and is smaller at adult. Removing every gene from the original selected RNA and long-gene contact panels retains the early whole-body difference .086 [.040,.131] on 7,323 genes (Etv1 .072, Top1/2b −.015). The adult difference outside those selected panels is .044 [−.002,.086] on 7,263 genes. Winsorizing 1% residual tails gives direct differences .099 [.060,.139] early and .061 [.020,.101] adult. Equivalent exon and intronic sensitivities give a similar pattern. [Body primary comparisons](results/stages/fans_confirmed/full_body_partial_correlations.tsv), [exon](results/stages/fans_confirmed/full_exon_partial_correlations.tsv), [intronic](results/stages/fans_confirmed/full_introns_partial_correlations.tsv), [body robustness](results/stages/fans_confirmed/raw_body_robust_correlations.tsv), [exon robustness](results/stages/fans_confirmed/raw_exon_robust_correlations.tsv).

On fixed external residual body-expression weights, the Bap1 biological-library continuous score gives adult Etv1 +.0126 [−.0019,.0271] and Top1/2b −.0054 [−.0321,.0212]. At P11/P12 the corresponding effects are +.0226 [.0010,.0443] and −.0058 [−.0374,.0258]. The direct Bap1-library differences are +.0180 [−.0218,.0579] adult and +.0284 [−.0242,.0810] P11/P12. In the reverse comparison, weighting the original external FANS biological-library scores by the independent Bap1 residual effects, the direct Etv1-minus-Top1/2b difference under fixed common-library CPM is +.0151 [.0006,.0296] adult and +.0269 [.0141,.0397] early. The two shared controls cancel exactly. All scores use centered weights and summarize relative gene responses, with uncertainty conditional on the weights and existing libraries. [Bap1 library scores](results/stages/fans_confirmed/full_body_bap1_library_signatures.tsv), [external direct score](results/stages/fans_confirmed/full_body_external_direct_signatures.tsv).

## Exact intronic position effect and starting control differences

The same 1,310 long genes are adequately measured under the established Bap1 and both external FANS intronic-decile assays. The estimates below use the first and last three exact filtered intronic deciles and the .5 paired-fragment pseudocount. Intervals use biological libraries in each study. The external direct score retains the two shared controls' covariance.

| Condition | Mean 3′-relative-to-5′ RNA response, log₂ | 95% biological-library interval |
|---|---:|---:|
| Adult Bap1 | +.0066 | [−.0191,.0323] |
| Etv1 KD | +.0171 | [−.0283,.0626] |
| Top1/2b KD | −.0800 | [−.1378,−.0223] |
| Etv1 minus Top1/2b | +.0972 | [.0430,.1514] |

Removing clipped or insertion-containing FANS pairs and using the same eligibility definition gives a direct Etv1-minus-Top1/2b difference of +.1013 [.0419,.1607] on 1,286 of these Bap1-measured genes. The data confirm the aggregate observation that Top1/2b KD has a negative within-contrast relative downstream RNA effect using this exact position assay. The measured RNA position effect is separable from total intronic amount. Among 1,332 parent primary Top1/2b long genes, whole intronic amount increases on average (+.116 [.025,.208]) while the mean ratio decreases (−.084 [−.140,−.028]). Among the 60 parent Brd4-only long genes with adequate Top1/2b measurement, the Etv1 and Top1/2b position effects are −.025 [−.074,.023] and −.161 [−.234,−.088], respectively. Bap1 in this previously defined gene group has a ratio response near zero. This provides a distinct experimental comparison for the sensitivity of the position measure.

The starting control groups have materially different intronic position levels. Across 1,322 externally measured parent primary long genes, the Etv1-minus-Top1/2b difference of responses is +.102 [.046,.158]. Its decomposition has a KD-to-KD difference of +.033 [−.018,.084] and a control-to-control difference of −.069 [−.100,−.038]. These estimates use identical genes, and shared controls cancel in both control difference and response difference. On the 1,310 common Bap1-measured genes the corresponding values are +.030 [−.020,.079] between KD groups and −.068 [−.098,−.038] between controls. Much of the direct difference arises from the different starting control levels. The matched Top1/2b control group has securely established source identity, but the comparison may also reflect differences in experiment-specific biological state or library preparation. The unselected control groups show little correlation of their mean ratio with STAR strand assignment (r=−.012) or opposite/sense intronic read fraction (r=−.276, Spearman −.049) across the 12 controls. These QC comparisons offer limited information about other preparation and biological variation.

![Exact FANS RNA position decomposition](figures/fans_gradient_controls.png)

[Vector figure](figures/fans_gradient_controls.pdf). Panel A plots each distinct physical library once on the same 1,322 genes, including the two shared controls as their own group. Panel B shows within-contrast effects, the differences between KD and between control groups, and the shared-control response difference. The individual group mean bars in A represent the exclusive labeled group, so the full matched control means also include the shared-control group. Intervals in B are biological-library Welch/Satterthwaite intervals.

The Top1/2b ratio response is sensitive to the exact control definition. For the alternative smaller source-fingerprint control subset, the parent primary long-gene estimate is −.083 [−.139,−.027], close to the confirmed −.084. Using all twelve controls gives −.032 [−.084,.019], and using last six numbered controls gives −.052 [−.148,.043]. Their weaker published expression and control-mixture correspondence is documented in the [control identity report](CONTROL_IDENTITY.md). The matched primary contrast remains justified by that external evidence. This sensitivity and the baseline-control difference make a direct mechanistic comparison of the two perturbations uncertain. A position effect can also arise through initiation dynamics, processing, termination or changing cellular state. [Full gradient effects](results/stages/fans_confirmed/raw_fans_library_gradients.tsv), [no-clipping analysis](results/stages/fans_confirmed/raw_fans_library_gradients_noclip.tsv), [direct gradient comparison](results/stages/fans_confirmed/raw_fans_gradient_direct.tsv), [decomposition](results/stages/fans_confirmed/gradient_control_decomposition.tsv), [library scores](results/stages/fans_confirmed/gradient_control_library_scores.tsv), [QC associations](results/stages/fans_confirmed/gradient_control_qc_correlations.tsv).

## Gene-specific cross-study intronic responses

On the identical 1,310 genes, the Bap1 exact total-intronic RNA response correlation is .127 [.045,.204] with Etv1 and −.016 [−.085,.052] with Top1/2b. The direct correlation difference is .143 [.051,.238]. The distal/proximal response correlations are .013 [−.071,.110] with Etv1 and −.055 [−.116,.003] with Top1/2b. Their direct difference .068 [−.035,.190] is unresolved. The provisional [same-feature context adjustment](PROVISIONAL_ETV1.md), whose Etv1 control set is now exactly confirmed, showed reduced total RNA association after independent normal-state adjustment and both measured exonic RNA responses. The Bap1 and Top1/2b positional responses do not show a concordant gene-level pattern in these data. [Common-gene correlations](results/stages/fans_confirmed/raw_fans_bap1_gradient_correlations.tsv).

The core Brd4 sync-TRAP independent raw RNA comparison is still underway. This will test whether the stronger previously observed Brd4 aggregate RNA association survives independently counted exon RNA and equal-depth/replicate sensitivity. The FANS results are based on independent reprocessing of the original biological samples and the Bap1 assays from the existing laboratory cohorts.


---

# Study - Perturbation RNA - Control Identity

<!-- research/investigations/perturbation_rna/CONTROL_IDENTITY.md -->
# Etv1 and Top1/2b FANS comparisons share two control libraries

The best-supported reconstruction of the original FANS RNA contrasts uses control replicates 1–6 for Etv1 and control replicates 1, 2, 7, 8, 9 and 10 for Top1/2b. The two controls reused in the second comparison are SRR39685817 and SRR39685816. This affects uncertainty in direct Etv1-versus-Top1/2b perturbation comparisons, so the analysis uses shared-control-aware biological-library score contrasts.

The complete 24 relevant FANS libraries were independently processed and validated on 18 December 2026. The remaining two Slc8a1 samples do not enter either six-control subset. I checked control membership before those two raw libraries completed.

## Evidence from published per-library RNA

The original article reports six control columns and six perturbed columns for each FANS panel. GEO deposits 12 numbered control libraries and two six-library KD groups. Exact stable transcript-to-gene mapping and independent processing allow sample-level within-condition expression fingerprints. For Etv1, all three body feature-selection variants recover controls 1–6 in the same published order, with a mean residual correlation of .613 over 694 source genes and the next six-control candidate score .558. The published control/KD orders are 3,4,5,6,1,2. The full exon and body fingerprints select the same subset. In the very small Top1/2b source panel, the most comprehensive body fingerprint selects controls 1,2,7,8,9,10 with mean residual correlation .535 over 123 genes, compared with .497 for the second best subset. The full exon fingerprint selects the same set, with a smaller gap (.303 versus .301). Restricting Top1/2b to the 68 single-reported-transcript genes changes the body fingerprint's best subset by replacing control 2 with control 4, and the best two subset scores are almost equal (.487/.486). On the 14 single-annotated-transcript genes, another subset ranks highest, with poorer individual effect agreement. The original contrast builder detected this discrepancy and stopped before assigning a final control set. [Initial pre-Slc fingerprint summaries](results/published_fingerprint_summary_body_pre_slc.tsv), [exon sensitivity](results/published_fingerprint_summary_pre_slc.tsv), [original error record](logs/contrast_membership_pre_slc.log).

## Independent use of the full released pooled coverage

I tested the ambiguous control identity with an additional measurement and a much larger genomic population. Previously recovered Zhao FANS bigWig files provide the released aggregate ctrl_1 and ctrl_2 tracks and the Top1/2b KD track. The earlier transcript-feature reconstruction and selected-effect agreement identify ctrl_1 as the Etv1 control track and ctrl_2 as the Top1/2b control track. I calculated exact gene feature-mean coverage ratios for ctrl_2/ctrl_1 and Top1/2b/ctrl_2 and compared them with both raw exon and whole-body gene-count ratios. Every comparison holds the raw Etv1 control group 1–6 fixed, and the Top1/2b/ctrl_2 objective uses the fixed six Top1/2b KD libraries and does not involve the Etv1 control reference. The raw control mixture is varied over every 924 possible six-member subset of the 12 FANS controls. I also evaluated all 66 two-member and 495 four-member mixtures to assess the possibility that the released pooled track used only the new controls. This compares RNA ratios on the same genomic features, so fixed gene span and measurement differences largely cancel. Normalization sensitivity includes the average of individually normalized raw-library CPMs and pooled fragment counts, and each candidate's LFC is median-centered for absolute discrepancy comparisons.

Across 10,432 expressed autosomal protein-coding exon features, the 1,2,7,8,9,10 six-library mixture gives r=.861 with the released control-control ratio and r=.861 with the released Top1/2b/control ratio. Among 4,926 genes whose features do not overlap another annotated gene, these rise to .873 and .879. The same ranking occurs with all 10,611 expressed whole-body features and 5,154 nonoverlapping genes. The median absolute log₂ discrepancies are approximately .04 for the matched control-control ratio and .05 for the matched Top1/2b/control ratio. The best other six-member candidate for the nonoverlapping exon control-control objective has r=.824. Four-member and two-member candidates give lower agreement and larger discrepancies. The result is stable when all originally selected genes are removed, and on odd and even chromosome groups independently. In total, the subset 1,2,7,8,9,10 ranks first under all 80 six-member candidate rankings from two count features, five population definitions, two aggregation methods and four correlation/discrepancy objectives. Each objective derives from the same biological samples and released pooled measurements, so 80 rankings are sensitivity checks rather than independent biological replications.

| Six-control subset | Raw exon count r, ctrl2/ctrl1 | Raw exon count r, Top1/2b/ctrl2 | Raw body count r, ctrl2/ctrl1 | Raw body count r, Top1/2b/ctrl2 |
|---|---:|---:|---:|---:|
| 1,2,7,8,9,10 | .873 | .879 | .855 | .858 |
| 1,4,7,8,9,10 (smaller fingerprint sensitivity) | .809 | .836 | .795 | .826 |
| 7,8,9,10,11,12 (all last six labels) | .689 | .705 | .712 | .734 |

These rows use individually normalized library means and nonoverlapping expressed genes. The first set is independently supported by the full selected-transcript sample fingerprints and the unselected pooled-expression reconstruction. I therefore use it as the confirmed Top1/2b control set, with the second and third sets and all 12 controls retained as additional analyses. [All candidate scores](results/control_panel_candidates.tsv.gz) · [Best ten ranks by objective and population](results/control_panel_ranks.tsv) · [Executable code](control_panel_identification.py) · [Resource and execution log](logs/control_panel_identification.log) · [Validated 24-library contrast membership](results/public_contrast_membership_pre_slc.tsv).

## Consequence for direct contrasts

The biological unit is an independently prepared RNA library in the external study. The original control groups overlap by two physical libraries. For direct Etv1-minus-Top1/2b contrasts, define the expression signature or distal/proximal RNA score on exactly the same genes in both comparisons. Each shared control receives coefficient −1/6 + 1/6 = 0 in the direct contrast. For the external RNA-signature comparison I use a fixed common-library CPM expression score so each shared sample carries identical score values. The 3′−5′ ratio measured within each library already cancels its size factor and also gives identical values for a reused control. The direct biological-library estimate combines the two sets of six independent KD libraries and the two sets of four unique controls. I use the independent remaining group variances with their actual contrast coefficients and a Satterthwaite interval. I retain TMM-based condition effect estimates for the primary gene-level comparisons and for direct biological-library comparisons involving disjoint library groups. The equal-depth sensitivity uses one thinned count vector per physical library, including the two shared controls. The shared-control contrast and its uncertainty were reproduced on a deterministic implementation check with explicit coefficients and hand-calculated degrees of freedom. [Implementation](shared_control_difference.py), [validation log](logs/shared_control_implementation_check.log).

The gene-level effect correlations and Bap1-side biological-library weight scores condition on the measured external effect estimates. The overlap between external control groups creates dependence between those estimated effect vectors. Their direct gene-level differences use the same genes and genomic-block resamples. The overlap-aware external biological-library contrast additionally addresses sample-score covariance. A separate four-unique-control-versus-four-unique-control comparison measures preperturbation control-set differences without the shared controls. The alternative full matched and metadata-numbered control definitions quantify sensitivity of the Top1/2b gene effects.


---

# Study - Perturbation RNA - Eomes Core

<!-- research/investigations/perturbation_rna/EOMES_CORE.md -->
# Eomes RNA in the complete core perturbation libraries

All 44 core external RNA libraries have independently verified raw exon-compatible STAR counts. This index collects Eomes-specific data without requiring the entire expression matrix to be reloaded. The M10 gene is ENSMUSG00000032446.14 (stable ID ENSMUSG00000032446, chr9:118478211–118486132, positive strand, 7,921 bp in zero-based half-open coordinates).

## External RNA effects and starting abundance

The full unblocked edgeR LRT and QL gene-level models use exact reconstructed FANS membership and all seven control and eleven Brd4 KD TRAP libraries. The external FANS primary assay is reverse-stranded nuclear exon-compatible RNA. Brd4 is unstranded sync-TRAP exon RNA after the documented 5-base trim. The two assays measure different RNA pools.

| External RNA perturbation | Controls / perturbed | Eomes exon LFC | LRT FDR | QL FDR |
|---|---:|---:|---:|---:|
| Etv1 FANS | 6 / 6 | −.518 | .538 | .427 |
| Top1/2b FANS | 6 / 6 | +.413 | .815 | .761 |
| Brd4 sync-TRAP | 7 / 11 | −1.103 | .000234 | .00762 |
| Slc8a1 enhancer FANS, all 12 controls | 12 / 2 | −.867 | .303 | .489 |

Etv1 whole-body Eomes RNA is −.500 (LRT q=.537), and Top1/2b body is +.242 (q=.873). The Slc8a1 exact control subset remains unconfirmed. Eomes was originally selected as a Brd4 loss gene in three published transcripts, mean reported LFC −1.275. The independently processed raw Brd4 gene effect has the same direction and similar magnitude.

The raw unstranded Brd4 CPM values show complete separation in these 18 libraries. The seven controls have ordinary CPM 43.37–121.73 (median 59.19), and the 11 Brd4 KD libraries 16.69–42.05 (median 27.26). The edgeR TMM-normalized mean control and KD CPM are 63.55 and 29.59. The library count table retains ordinary per-library CPM, raw counts, assigned count total, STAR unique fraction and membership. The TMM gene model estimates the reported LFC; the ordinary CPM range is a descriptive sample QC and distribution check.

The primary Bap1 reference estimates show Eomes reduction adult exon-compatible RNA LFC −1.314, adult Salmon −1.454, and P11/P12 Salmon −1.409, with adjusted q values 3.85 × 10⁻¹⁶, 2.33 × 10⁻¹⁸ and 3.34 × 10⁻²³ respectively. These are separately measured Bap1 cohorts. The Bap1 and Brd4 RNA changes are therefore directionally aligned, but Eomes abundance alone cannot establish a shared causal mechanism.

## Data entry points

- [Exact Eomes M10 gene annotation](results/eomes_core_gene.tsv).
- [Eomes per-library counts and CPM in all 44 core external libraries](results/eomes_core_library_counts.tsv). Includes the primary assay-specific exon count and all STAR strand columns. The FANS whole-body counts are additionally present for 26 FANS libraries. No filtered-intronic value is available for this short Eomes gene in the parent's long-gene decile annotation. [Feature availability](results/eomes_core_availability.tsv).
- [Primary contrast membership and original library identifiers](results/eomes_core_membership.tsv). Etv1 control 1 and 2 are shared with Top1/2b. [Control identity evidence](CONTROL_IDENTITY.md).
- [Eomes raw fitted effects and alternate-control sensitivities](results/eomes_core_per_perturbation_effects.tsv), with separate [fit availability](results/eomes_core_fit_availability.tsv).
- [Bap1 Eomes per-library normalized RNA abundance across three established measurements](results/eomes_core_bap1_library_counts.tsv) and [original Bap1 fitted effect rows](results/eomes_core_bap1_effects.tsv).
- [Core external raw STAR matrix](results/star_counts_primary.tsv.gz), [unstranded matrix](results/star_counts_unstranded.tsv.gz), [reverse-strand-compatible FANS matrix](results/star_counts_R2sense.tsv.gz), [FANS body matrix](results/body_counts_body.tsv.gz).
- [Full verified external candidate table](results/public_candidate_contrasts.tsv), [all external library QC](results/public_alignment_qc.tsv), [original sample archive manifest](results/sample_manifest.tsv).
- Each external accession has `results/star/<SRR>/ReadsPerGene.out.tab` and a `complete.json` describing source archive integrity, full paired-read QC, mapping statistics and output hashes. The raw experimental core Brd4 and FANS models and normalized logCPM, normalizations, and R fits are under `results/public_de/<contrast>_*`. Whole-body FANS models are under `results/public_de_body/`.
- The original three Bap1 effect sources are `../rna/tables/adult_te_age_sex_adjusted_genes.tsv`, `../rna/tables/salmon_adult_adjusted_genes.tsv`, and `../rna/tables/salmon_p12_adjusted_genes.tsv`, and corresponding normalized-count sources are documented in the Eomes library table and `sample_scores.py`.

The compact Eomes tables were produced by [eomes_core.py](eomes_core.py) using the assembled core matrices and existing Bap1 RNA sources. Every available raw count and library sample is retained. [Execution log](logs/eomes_core.log), [reproduction](REPRODUCE.md).
