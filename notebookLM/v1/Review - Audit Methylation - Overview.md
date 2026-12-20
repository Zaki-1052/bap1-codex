# Review - Audit Methylation - Overview

<!-- research/reviews/audit_methylation/README.md -->
# Final audit of the legacy methylation and GST-MeCP2 analyses

**Scope.** This review concerns the existing Bap1 Math1-Cre cerebellum methylation analysis and its connection to GST-MeCP2, conducted for primary Astra as part of Zara's closing audit. It reads the synchronized lab code and tables, preserves the original inputs, and writes independent corrections in this directory. It does not initiate a new experimental investigation. The main Astra work has already addressed the inadequate DMR variance, the distinct chemical species, missing reference coverage, the pUC19 control, and the strong local CAC association. See [main findings](../../FINDINGS.md), [DMR model](../../investigations/assay_model/README.md), [count model](../../investigations/counts/README.md), [dyads](../../investigations/dyads/README.md), [GST/non-CG](../../investigations/noncg/README.md), and [Tet legacy review](../tet_legacy/README.md).

The existing lab paper's outline and detailed figure notes treat sections 59–91 as evidence toward TET blockade, a neuronal direct 5hmC-to-5mC route, and MeCP2 reading chromatin. Several central calculations can be reconstructed. Some selected denominators and causal interpretations require correction. The most serious newly verified problem is a GST gene cache intentionally filtered to significant 5mCG DMRs by its producer, then consumed as though it covered every eligible GST-assigned gene. This strongly inflates a subsequent enrichment. The primary Astra fixed-coordinate analyses use different inputs and are unaffected by this particular selection.

Start with the [impact register](impact.md), [correction figure](figures/denominator_corrections.pdf) and [tested R replacement](correct_gene_handoff.R). The four changes with the greatest consequence for the draft are:

- The significant-mC filter in the GST gene cache inflated the coordinated-GST association. The corrected joint-assay odds ratio is about 1.79 using the nearest peak or 1.96 using any assigned gain peak. The original 5.16 value depends on assigning unmeasured GST statuses and GST-conditioned DNA categories to the universe.
- The 359 purported no-methylation-change genes have unresolved 5mCG changes, substantial 5hmCG changes and local CAC increases at 949/972 measured associated GST gain peaks. H2AK119ub changes are enriched, but ligand-independent recruitment is unsupported.
- The two legacy mediation fractions are algebraically redundant with their standardized PC1 slopes. The neuronal stoichiometry slopes do not show a clear group difference, and true categorical A→B PC1 transitions do not preserve the claimed near-stoichiometric group mean. None identifies a TET-first or direct reverse-conversion route.
- MeCP2-GST continues to show directional co-occurrence with CG, CH and chromatin changes. The original peak-based and developmental comparisons require explicit denominators, common-region support and separate recognition of an affinity reagent from endogenous occupancy.

## 1. GST gain is associated with CG change, but the Figure 4C Fisher estimand is incorrect

The lab's adult section 11, section_11_mecp2_correlation.R lines 136–184, counts significant 5mC DMR intervals overlapping GST-up and GST-down peaks. It treats the four marginal counts as a Fisher table. A single gene interval can contribute to both columns. All non-overlapping DMRs are omitted. Section 83 Figure 4C and docs/figures/figure4_findings.md give OR 5.13 and describe preferential overlap of hypermethylated regions with GST gains. The plotted marginal rates are correct.

We reproduced the archived peak overlap and significance definitions exactly using the April run-5 DMR table, lowest q per symbol, and the original adult GST BED lists. The original Fisher OR 5.126 and p=1.27×10⁻³³ reproduce if the marginal overlap events are treated as exclusive observations. There are 76 DMR records counted in both event columns.

| 5mCG DMR group | N | GST gain only | GST loss only | Both | Neither |
|---|---:|---:|---:|---:|---:|
| Higher | 7,513 | 491 | 95 | 47 | 6,880 |
| Lower | 3,262 | 137 | 196 | 29 | 2,900 |
| Below q threshold | 10,194 | 127 | 69 | 13 | 9,985 |

A valid descriptive comparison for each outcome uses the full denominator.

- Any GST gain is seen at 538/7,513 (7.16%) higher vs 166/3,262 (5.09%) lower 5mCG DMRs. Conditional Fisher OR 1.439 [1.200,1.731]. The autosomal chromosome-deletion interval is 1.413 [1.073,1.861]. Among intervals overlapping any tested GST peak the OR is 1.405 (538/7,209 vs 166/3,059).
- Any GST loss is seen at 142/7,513 (1.89%) higher vs 225/3,262 (6.90%) lower 5mCG DMRs. OR .260 [.208,.324]. The autosomal chromosome-deletion interval is .253 [.199,.322].
- Among the minority with exactly one significant GST direction, a gain-only result occurs at 491/586 vs 137/333. Conditional direction OR 7.375 [5.362,10.203]. The autosomal chromosome-deletion interval is 7.487 [5.104,10.983]. This restricted question retains a substantial directional association.

The ordinary Fisher intervals treat genomic records as independent. The chromosome-deletion intervals describe genomic sensitivity within the lab cohorts, and exclude nonautosomal intervals. They provide no additional animal replication. The archived q calls retain their previously documented variance problem. A half-open coordinate sensitivity changes no significant overlap counts and an all-interval sensitivity changes little.

[Reproduction script](gst_legacy_overlap.py) · [Category denominators](results/overlap_categories.tsv) · [ORs and sensitivity](results/overlap_odds.tsv) · [Log](overlap.log). Use the disjoint table or separate gain/loss outcomes for the draft. Report the conditional direction odds if the question concerns direction among GST-responsive regions.

## 2. Section 59 silently conditions GST availability on significant CG 5mCG

The producer section_11_mecp2_correlation.R lines 213–218 joins mC DMR rows to a GST gene table. Lines 332–341 **explicitly filter significant mC** before writing mecp2_gene_level_correlation.tsv. The source cache holds exactly 9,824 GST-annotated significant mC genes, with no below-threshold rows. The archive's mod_difference and q values match the current April run-5 DMR source on all 9,824 records. The old January source matches zero differences, establishing that this issue is selective filtering of the correct run.

Section 59 lines 81–102 calculates the peak-assignment weighted fold on raw GST peaks, then left joins this full gene summary **to the significant-only cache**. Lines 115–128 left join the reduced cache into the 23,150-gene H2AK119ub master. The current 59 master has 13,328 missing GST nearest FDRs. Independent construction from the adult GST annotated peak file resolves 10,513 of those missing rows. All 7,117 GST-annotated, mC-tested but below-q genes were absent from the original cache. Section 60 lines 84–96 and Section 86 panels C/D then label missing values as “Not Significant”. Sections 74 and 76/78 also use this affected master to define GST-up.

There is a second classification error. Section 59 lines 289–294 and section 60 use the FDR for the nearest TSS peak with the **sign of a weighted mean over all assigned peaks**. Four records are called GST-up when their significant nearest peak actually decreases (Plcb1, Syne1, Rbm24, Fam184a). A coherent nearest-peak call uses the Fold and FDR from the same peak. The mean of assigned peak folds can be shown separately as a descriptive value. Any-peak calls need separate gain-only, loss-only and both categories, since 164 matched symbols have both. Conc in DiffBind is on a log₂ scale. Section 59 lines 81–87 uses it as a direct linear weight and drops Conc=0 rows. Applying 2^Conc instead changes the sign of 193/9,820 weighted scores despite high rank agreement. A ratio of summed back-transformed control and mutant concentrations changes 571 signs, measuring the aggregate assigned peak concentrations. Neither calculation establishes gene-body occupancy or its significance.

The current master reproduces the 79 up and 34 down figures in logs/a2/59_rerun.txt, while archived section 60, 60_mecp2_status_stats.tsv, has 78 and 35 for mC/5hmC. This separate discrepancy suggests an older or differently aggregated master was used for section 60, although we did not identify the specific earlier input.

The corrected profiles retain the qualitative K119ub association, with lower effect magnitudes under the any-peak rule.

| Definition | GST group | n with quantifiable relative gene-body H2AK119ub | Mean log₂FC |
|---|---|---:|---:|
| Original weighted + nearest FDR | Up | 79 | +0.621 |
| Original weighted + nearest FDR | Down | 34 | −0.039 |
| Correct nearest peak, all GST-assigned genes | Up | 153 | +0.645 |
| Correct nearest peak, all GST-assigned genes | Down | 72 | −0.015 |
| Any assigned significant peak | Gain only | 1,801 | +0.324 |
| Any assigned significant peak | Loss only | 503 | −0.045 |
| Any assigned significant peak | Both | 164 | +0.143 |

These are relative gene-body H2AK119ub point estimates, with adaptive pseudocount and between-condition median scaling. The small group-mean loss effect cannot establish that each losing locus has unchanged H2AK119ub. The normalized assay can test local relative redistribution. It cannot establish absolute ubiquitin mass.

[GST source-version and missingness check](legacy_versions.py) · [Version comparison](results/GST_cache_version_overlap.tsv) · [Complete/missing records](results/GST_gene_cache_missing.tsv.gz) · [GST call reconstruction](gst_gene_audit.py) · [Class crosswalk](results/GST_class_crosswalk.tsv) · [Sign mismatch genes](results/GST_sign_mismatches.tsv) · [Weighted summary sensitivity](results/GST_weighting_sensitivity.tsv) · [Corrected profiles](results/GST_profile_revisions.tsv).

## 3. Section 74's coordinated DNA/GST enrichment is inflated by selecting mC hits for GST availability

Section 11d, lines 350–358 and 432–439, exports mecp2_coordinated_genes.tsv only for genes assigned a GST peak. There are 6,069 such records from the 6,589 full symbol-level canonical mC-up/hmC-down DMR combinations. All 520 missing combinations lack an adult GST-assigned symbol. Section 74 lines 75–121 reuses this GST-conditional list for DNA coordination and the significant-mC-conditional §59 cache for GST calls in a 23,150-gene universe. The resulting claim of a 5.16-fold coordinated DNA/GST relationship is an example of circular denominator selection.

| Gene population and GST definition | GST-up coordinated / all GST up | Other coordinated / all others | OR [ordinary 95% interval] |
|---|---:|---:|---:|
| Original master, weighted sign + nearest FDR | 51/79 | 6,018/23,071 | 5.16 [3.19,8.51] |
| Old cache measuring significant mC genes only, coherent nearest | 48/75 | 6,021/9,747 | 1.10 [.67,1.84] |
| All GST- and mC-tested symbols, coherent nearest | 48/96 | 6,021/16,807 | 1.79 [1.17,2.73] |
| All GST- and mC-tested symbols, any significant GST gain | 791/1,560 | 5,278/15,343 | 1.96 [1.76,2.18] |

The association survives on the larger matched population with a less pronounced relative effect. The old-cache-only comparison answers a separate conditional question among significant mC genes, where both gain and loss groups can have more extreme CG shifts. It cannot establish that no association exists in the broader eligible population.

The coordinated list also propagates to sections 76, 78, 83 and 84, which can omit real coordinated-DMR genes from “coordinated” or assignment-intersection categories. Reconstruct coordination from paired DMR intervals when it is the DNA classification of interest, without using GST assay eligibility. For a test involving GST, require an explicitly supported GST category and preserve missing assays. [Gene membership correction](results/coord_definition_membership.tsv.gz) · [Enrichment revision](results/coordinated_GST_enrichment_revisions.tsv).

## 4. Section 67 identifies GST gain with unresolved 5mCG

Section 67 reads 65_mecp2_bound_no_methylation_genes.tsv, whose generating step is absent from the current §65 code. We regenerated the exact set of all 359 symbols from the original DMR and GST tables. It consists of **at least one significant GST gain peak assigned to the symbol and 5mCG q≥.05**, from the archived DMR model. The median control 5mCG is 75.26% (range .758–95.49%). In this candidate set, 181/359 have significant 5hmCG calls by the archived model. 49 have |Δ5mCG|>1 pp and 110 have |Δ5hmCG|>1 pp. Only 21 have significant GST increase at the nearest assigned peak, while three have significant nearest-peak loss. These results are consistent with the any-gain assignment rule.

Section 67 counts positive **relative point estimates** of H2AK119ub gene-body shift, without testing their individual significance. Its denominator is all other genes with finite signal. The published enrichment is numerically real. Restricting to eligible comparison groups does not eliminate it.

| Candidate definition / background | Positive relative H2AK119ub in candidate | In comparison | OR |
|---|---:|---:|---:|
| Legacy list / all finite signal | 259/356 | 10,107/22,027 | 3.149 |
| Legacy list / both GST and mC tested | 259/356 | 7,689/16,201 | 2.956 |
| Legacy list / GST tested, mC q≥.05 | 259/356 | 2,719/6,458 | 3.671 |
| Both CG q≥.05 / GST tested, both CG q≥.05 | 123/176 | 1,611/4,024 | 3.475 |

A group with no significant mC or hmC result has unresolved changes. The main Astra count-based modelling can test a defined bound for the total modification, but even total equivalence does not establish equivalence of ligand-relevant chemical forms at local GST peaks. See [candidate membership](results/GST_no_mC_legacy_candidates.tsv.gz), [odds and exact intervals](results/GST_no_mC_K119ub_OR.tsv), [count-model subset](results/GST_no_mC_count_reanalysis.tsv).

The original section 67 and 86 wording (“unmethylated”, “no methylation change at all”, “proof” of K119ub-directed recruitment) requires replacement. A more defensible claim is that GST gains can accompany relative H2AK119ub increases among genes whose 5mCG test does not cross the specified q cutoff. This association is compatible with shared DNA or chromatin remodeling and does not establish biochemical recognition of H2AK119ub by GST-MeCP2.

## 5. Section 71's ratio mixes two opposite biological directions

At lines 123–134 the code requires |Δ5hmCG|>.001 and computes log₂(Δ5mCG/−Δ5hmCG), retaining finite values. This includes both reciprocal directions. It nevertheless labels the entire positive ratio set as “canonical mC up/hmC down”. The opposite sign pair has an equally positive ratio. There are 12,149 ratio-finite records, of which 3,158 are mC-down/hmC-up and 8,991 mC-up/hmC-down. The pooled Spearman .014 and pooled R² .00096 reproduce, but the association changes sign across the two actual categories.

| Population | n | Spearman ratio vs GST | R² ratio alone | R² K119ub alone | R² K119ub + ratio |
|---|---:|---:|---:|---:|---:|
| Legacy combined | 12,149 | +.014 | .0010 | .0738 | .0740 |
| mC-up/hmC-down | 8,991 | +.115 | .0150 | .0755 | .0791 |
| mC-down/hmC-up | 3,158 | −.190 | .0430 | .0612 | .0854 |

The interactions are also larger relative to the additive ratio model (.0947 and .1063 total R² in the two separate groups). Across all 16,557 records with finite original mean GST and K119ub estimates, using both component differences gives .0384 R² for CG changes alone, .0706 for K119ub, and .0869 combined. These in-sample descriptive values and signs are not reader-specific dose-response estimates. The raw means combine nearest-gene peak assignments, separate gene bodies and heterogeneous biological samples. Ratios also discard all same-direction changes and magnify differences near a small denominator. The new primary analysis of CAC, CG fractions, density and chromatin at common genomic windows is preferred.

[Ratio population](results/ratio_population.tsv) · [Split and component models](results/ratio_model_revisions.tsv).

## 6. Section 90 mediation cannot distinguish TET-first and DNMT3A-first

The legacy output has standardized correlations of control PC1 with ΔM=.279977 and ΔH=−.352193, reproducing Table 90 exactly. The raw absolute slope is actually larger for ΔM (.008630 vs .006579 for H). The distinction arises from separate outcome variances. A standardized slope is an association in units of outcome SD and cannot adjudicate a biochemical pathway on its own.

Section 90 fits both PC1→ΔH→ΔM and PC1→ΔM→ΔH, then interprets the larger fraction mediated as mechanism preference (lines 647–738). Let a=r(PC1,ΔM), b=r(PC1,ΔH), c=r(ΔM,ΔH). With an intercept and complete observations, the H-mediator fraction equals b(c−ab)/(a(1−b²)). The M-mediator fraction equals a(c−ab)/(b(1−a²)). Their ratio is therefore [b²/(1−b²)] / [a²/(1−a²)].

It is independent of c when the indirect effects are nonzero and exceeds 1 when |b|>|a|. The reported fractions .714613 and .429229 have ratio 1.664875. The ratio from the PC1 correlations alone is also 1.664875. Thus the second mechanism test is mathematically implied by the first standardized gradient. There is no independent mediation evidence. In addition, the outcome and mediator are mutually exclusive chemical forms measured together and both can respond to common cell and locus properties. Temporal and causal order are missing. The [primary fixed-coordinate comparison](../../investigations/contacts/cg_response.md) treats predictive contributions as associations, so this correction does not change its interpretation.

[Reproduction and algebraic check](compartment_audit.py) · [Coefficients](results/mediation_algebra.tsv).

## 7. Section 91 and Figure 3D stoichiometric interpretations

At section 91 lines 330–374, the negative association of control H with mutant-control H is considered evidence for blocked production and against active removal. The association is real beyond sharing controls. On separately covered named source intervals, Spearman correlations are −.595 for baseline and contrast in batch 1 and −.554 in batch 2. With baseline from the opposite batch they are −.537 and −.567. The difference includes shared-control measurement coupling, but the independent baseline association remains substantial. Higher initial H can predict more H loss under several mechanisms and does not establish which TET oxidation or removal process changes. 5hmCG is a product of TET oxidation of 5mCG and can participate in additional TET oxidation. It does not directly measure TET substrate availability or flux.

Section 78 and Figure 3D report slopes of ΔM on ΔH near −1 in neuronal genes (−.995) versus −.949 in non-neuronal genes. They treat significance relative to −1 in one group and non-significance in another as evidence of different biochemical pathways. The direct slope difference is −.046 in the original all-chromosome data. In autosomes it is −.044 [−.178,+.090] by chromosome deletion. This directly addresses the difference in slopes. On the clean interval-matched data, using cross-batch covariances as a sensitivity to within-pool shared-read errors, the slopes are −1.067 neuronal and −1.042 non-neuronal, difference −.025 [−.187,+.137]. These intervals concern genomic variation in the study, not animal replication.

A slope of −1 means that Cov(Δ(M+H), ΔH)=0 when an intercept is fitted. It does not imply Δ(M+H)=0 gene by gene. Indeed 1,906/4,118 neuronal genes have |Δ(M+H)|>1 pp, and average total classified modification changes by −.222 pp. The two components can also share biological and sampling covariance. A near−1 slope cannot identify direct reverse conversion of 5hmCG to 5mCG. The original overall slope −.959 is numerically less steep in magnitude than −1, despite figure3_findings.md describing it as “steeper-than-(−1) toward net mC gain”.

[Baseline controls](results/baseline_coupling.tsv) · [Slope revisions](results/stoichiometric_slopes_revision.tsv). The [primary count-based equivalence tests](../../investigations/counts/README.md) and [strand/dyad checks](../../investigations/dyads/README.md) give more interpretable evidence about total modification and chemical components, without identifying enzyme flux.

## 8. Local CAC explains much of the apparent absence of DNA effects in the section 67 candidate set

The [main GST study](../../investigations/noncg/README.md) independently measured modified CAC at the original 401 bp GST peak set. We cross-referenced these existing measurements with the significant gain peaks assigned to the section-67 candidate symbols, converting the original one-based closed DiffBind coordinates to their zero-based half-open genomic interval. There are 1,013 up peaks associated with the 359 symbols. Among the 972 with existing autosomal non-Cre CAC measurements (338 symbols), **949 increase modified CAC and 793 increase by more than five points**. Their median change is +10.19 pp. At least one associated GST gain peak increases CAC for 333/338 represented symbols. Therefore the example originally used to argue that MeCP2-GST changes without DNA modification actually retains strong evidence of local non-CG remodeling.

These are peak-level estimates from group tracks and the genes are defined using GST association and archival mC significance. The results establish spatial co-occurrence at the predicted ligand context. They do not prove that the reagent is specific for modified CAC or exclude access and other chromatin mechanisms. The existing primary comparison evaluates the same association with additional controls. [Peak link](results/GST_no_mC_candidate_gain_peaks_CAC.tsv.gz) · [Summary](results/GST_no_mC_candidate_CAC_summary.tsv) · [Script](age_and_peaks_audit.py).

## 9. Figure 4 peak annotation and age comparison

The original §75 Figure 4B annotation counts reproduce. A tested-peak denominator supports the local relative redistribution pattern too.

| Annotation | N tested GST peaks | Gain fraction | Loss fraction |
|---|---:|---:|---:|
| Distal intergenic | 63,982 | 6.21% | .37% |
| Intron | 79,897 | 3.94% | .93% |
| Promoter | 27,031 | .64% | .36% |

The relative signal gain is concentrated more at distal peaks and the relative loss more at intronic peaks. This does not quantify absolute redistribution, movement of endogenous molecules, or the fate of total genome-wide affinity signal. Section 75 uses the significant-mC-restricted §59 table for its gene-body proxy, although the plotted quantity is an average over symbol-assigned GST peak fold changes. The newer emseq-repo §60_03 uses separate collapse rules and back-transformed concentrations and is more explicit about those estimands. Summed concentrations across a tested set remain relative signal and do not establish whole-genome occupancy.

[Annotation denominators](results/GST_peak_annotation_denominators.tsv).

Section 77/83 Figure 4D/E compares two separately tested young-to-adult peak sets with different genotype-specific normalization and peak coordinates. In the original comparisons there are 10,930 gain and 2,822 loss peaks among 397,170 tested controls, and 23,117 gain and 10,646 loss peaks among 395,715 tested mutants. These are respectively 2.75% and .71%, versus 5.84% and 2.69%. The more numerous significant age changes in mutants occur in both directions. A contrast of FDR call counts from separate tests is insufficient to identify a genotype-by-age interaction because significance depends on magnitude, variance, selected loci and normalization.

Only 427 exact coordinates are common between the complete control and mutant peak sets. Of the 7,305 “shared loci” in §77d (both individually significant age gains and any physical overlap), only 39 have exact bin coordinates. The other 7,266 overlap different intervals. One mutant row is used twice, a negligible duplicate here. We reproduced the legacy paired comparison and median log₂ folds of 1.829 and 2.241. The 22.5% stated in the figure text refers to a ratio of these log₂ values. The median paired difference is +.344 log₂, equivalent to a 1.269 ratio of age fold changes, conditional on the doubly selected overlapping peak subset. On the 427 exact-coordinate common records, the median paired difference is −.019 log₂ overall and +.242 among the 39 doubly significant gains. Exact overlap is sparse because the separate peak sets use different summit centers, so the 427 sites are not an unbiased estimate of all age-responsive loci either.

The original direction encoding is correct. The archived Fold is young/adult and is negated to show adult/young. It agrees with the sign of the reported group-concentration difference at 97.0% of controls and 97.9% of mutants, with occasional differences expected for fitted fold and observed concentration. A direct common-region, normalization-aware genotype-by-age contrast remains necessary for the claim of excess developmental gain. The main Astra study already supports an adult-specific CAC-associated GST signal using individual libraries and a fixed window panel.

[Age denominators](results/age_count_denominators.tsv) · [Exact common coordinate directions](results/age_status_exact_joint.tsv) · [Paired effects](results/age_paired_fold_sensitivity.tsv) · [Reproduction source](age_and_peaks_audit.py) · [Log](age.log).

## 10. Small operational and annotation corrections

- The original shared configuration independently deduplicates CG M and H by minimum q for each symbol. There are 11 symbols for which the selected coordinate records differ between the two chemical forms. The [specific records](results/independent_q_dedup_wrong_intervals.tsv) are preserved. Main Astra has already adopted a coordinate-based gene unit. The aggregate result is robust to this small number, but calculations of total or share at a specific discordant symbol mix separate loci.
- In section 64b, control and mutant rows are ordered by sex then batch, while hardcoded labels use F-B1, M-B1, F-B2, M-B2. The two middle pairs are swapped in the plot. [Correct label table](results/global_pair_label_correction.tsv). The underlying four matched contrasts and their means remain valid. Section 64c also omits the small untyped component from its composition stack, while total modC in the upstream table includes it. Labels and figures should use both definitions explicitly where required.
- Section 22 reads only the first four sample columns (batch 1 sex-by-genotype) from an eight-pool adult expression table in its per-sample ratio plots. Group-mean DMR ratio calculations use all eight. Section 23/24 baseline 5hmCG also uses the two batch-1 control columns intentionally or as leftover four-sample code. The sample order is correct for those four. Any claim of eight-pool validation from these four-column figures should be narrowed. The primary analysis uses explicit sample identifiers and all relevant pools.
- Section 102's adult K119ub peak q direction and denominator analysis has already been exactly reproduced in [spatial/legacy](../../investigations/spatial/legacy.py), and the more appropriate adult models and effect distributions are reported in the primary count analysis. The script's labels call non-significant DiffBind peaks “Invariant”. This is a threshold class and cannot establish equivalence. The primary report correctly uses below-threshold language.

## Provenance

Reviewer Codex thread 01a28cd4-5cec-7190-b8db-732c298f49f6. All source references beginning with section numbers refer to repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections/ unless specifically noted. Full source paths and run hashes are provided in sources.tsv when the audit is complete. The Figure 3–5 claims are from lab draft figure notes and accompanying results documentation, not from a verified submitted manuscript. The newer EM-seq scripts are separate analyses of mCH, with their own assay definitions.

## 11. Section 29/91 compartment changes do not all switch A/B sign

The section 29 classification at lines 118–123 uses significant PC1 difference above +.30 or below −.30. It then labels these groups “B to A” and “A to B”, irrespective of baseline and final PC1 signs. Section 91 inherits these categories as transitions in its interpretation. Combining the stored mean control PC1 with the reported difference gives a direct check.

| Legacy label | Actual PC1 point sign state | n | Δ5mCG pp | Δ5hmCG pp | Δ(M+H) pp |
|---|---|---:|---:|---:|---:|
| A to B | A→A | 118 | +3.47 | −2.73 | +.74 |
| A to B | A→B | 45 | +1.16 | −1.98 | −.82 |
| A to B | B→B | 39 | +.82 | −1.11 | −.29 |
| B to A | A→A | 243 | −1.15 | +1.33 | +.18 |
| B to A | B→A | 112 | −.99 | +1.26 | +.27 |
| B to A | B→B | 72 | −.72 | +1.19 | +.46 |

Among “Stable” records there are also 199 point-sign A→B crossings and 74 B→A crossings that fail the significance-and-size screen. One mutant PC1 value is zero and is treated as B following the original control convention. The sign crossings describe fitted PC1 point states at the TSS-assigned bin. They do not establish discrete state transitions for each animal or for the whole gene.

Section 91's cited A→B mean ratio |ΔM|/|ΔH|=108.7% and sum +.195 pp describe the legacy negative-shift class with 202 genes. The 45 significant and actual A→B crossings have ratio 58.4% and mean sum −.823 pp. The original negative-shift mean is largely influenced by the 118 genes assigned A→A. Even the group-average total differs when using the intended transition definition. Label the original 427 and 202 groups as positive/negative significant PC1 shifts and use exact sign crossings when requesting transitions. The primary fixed-coordinate interpretation already distinguishes continuous PC1 movement from categorical sign changes.

[Direct crosswalk and mean effects](results/compartment_shift_sign_crosswalk.tsv) · [All assigned bin records](results/compartment_shift_sign_records.tsv.gz) · [Executable check](shift_category_audit.py).

## 12. Standalone corrected handoff

A [base-R replacement](correct_gene_handoff.R) implements the independent GST peak assignment and DNA coordination definitions. It reads the exact original peak and DMR tables. It writes a full GST lookup, coordinate-paired DNA classification, a revised §59 master, §60 profiles with the missing category, and §74 measured-universe and contingency tables. The original files are preserved. The [run log](handoff.log) confirms successful execution.

This implementation selects the nearest peak's Fold and FDR together, stores its coordinates, includes an any-assigned-peak direction category, and reports weighted and unweighted mean log₂ fold as separate descriptive estimates. The CG pair uses exact chromosome, start, end and symbol keys. It excludes the 42 interval records of ambiguous multi-locus symbols from symbol-level tests, retaining them in the interval table and an ambiguity export. This avoids selecting different records by q. It yields 6,597 canonical coordinate records overall and 6,580 canonical unique-symbol records. The corrected §74 joint universe is 16,886 measured, unique interval symbols with available GST assignment and K119ub-master membership.

| Definition | GST gain and coordinated / all GST gain | Other coordinated / all others | OR |
|---|---:|---:|---:|
| Nearest assigned peak | 48/96 | 6,014/16,790 | 1.792 [1.174,2.735] |
| Any assigned significant gain | 790/1,559 | 5,272/15,327 | 1.959 [1.762,2.179] |

This independent R implementation agrees with the Python legacy-definition reproduction above, despite using a stricter coordinate unit. The nearest-only and any-gain estimates describe different peak-assignment summaries. The underlying FDR estimates and gene association are still archival data and retain the documented limitations. The exact primary analyses at common genomic loci remain preferred.

[Replacement tables](results/portable_correction/) · [§74 corrected association table](results/portable_correction/74_pairwise_associations_corrected.tsv) · [Repair map and rerun guide](reproduce.md).

## 13. Additional model checks, including the strongest Figure 3 prediction claim

The primary GST analysis already reconstructed the section-62 regression and supplied CAC. We corrected the smaller specification inconsistency at section 62 lines 207–211. Its differential “CG only” model contains mCG change, while its full model also contains hmCG change. Using both CG components in the standalone model changes R² from .012761 to .012941. The partition's apparent chromatin-unique contribution changes .160438 to .160258, a negligible quantitative correction. The section-62 comparison still omits measured non-CG predictors and uses sparse modification tracks integrated over bases, which blend modification fraction, CpG density and observation support. The [primary sequence and chromatin model](../../investigations/noncg/README.md) provides the relevant improvement. [Balanced CG predictor table](results/section62_corrected_predictor_sets.tsv).

Section 24 calls control baseline H2AK119ub, control ATAC peak count and CpG density the “DNMT3A recruitment” model, and baseline control 5hmCG with control ATAC peak count the “TET impediment” model. At lines 133–139 the K119ub feature is gb_ctrl_signal. The ATAC peak-count inner join at lines 156–159 and 195–199 excludes genes with no assigned control ATAC peak, yielding 11,937 model genes and 6,192 archival mC hyper-DMR calls. The 0.69645 and 0.79306 AUCs reproduce in a binomial GLM on the archived feature matrix. The negative H2AK119ub standardized coefficient (−1.049 in the full model) also reproduces. It describes how constitutive baseline assay signal predicts an outcome. It cannot establish the effect of induced H2AK119ub change or measure recruitment of DNMT3A. The “TET impediment” model tracks an initial chemical state and does not directly measure TET activity either.

The association with starting DNA is real beyond a same-control calculation. On 10,662 clean original feature records with exact genomic keys and finite relative gene-body K119ub change, baseline 5hmCG plus ATAC predicts continuous Δ5mCG with in-sample R² of .258 for batch 1 and .245 for batch 2 when the DNA baseline comes from the other batch. Adding relative K119ub change to opposite-batch baseline CG and ATAC raises R² from .264 to .313 and .253 to .305. These are descriptive genomic prediction comparisons with measured concurrent chromatin response. The two chemical/enzymatic explanations cannot be ranked by these association models. The primary investigation already shows that regions with increased H2AK119ub can gain or lose DNA modification depending on developmental and chromatin context.

[Archived prediction reproduction](results/section24_model_reproduction.tsv) · [Opposite-batch diagnostics](results/section24_batch_split_continuous.tsv) · [§23 baseline model](results/section23_model_reproduction.tsv) · [Code](model_audit.py) · [Run log](models.log).

The retained count-model sensitivity of the 359 §67 candidates gives 311 clean autosomal and interpretable original region records. Among these, 135 show an edgeR 5hmCG change and 85 show a total modC change, while one shows a 5mCG change. Only 14 pass the primary model's ±1 pp equivalence bound for total modC. These estimates are from the primary count study and have its modelling assumptions. [Full numerical summary](results/GST_no_mC_count_model_summary.tsv).

[Summary figure](figures/denominator_corrections.pdf) presents the key GST overlap, eligibility, and ratio corrections. The linked tables preserve all plotted source counts and ordinary genomic-record intervals.

## 14. Newer EM-seq repository handoff

The newer emseq-repo scripts address several of the older implementation problems. Section 60_01 and 60_02 use the nearest GST peak's Fold and FDR together. Section 60_02 considers GST significance undefined without an assigned peak, preserves a complete mCH-and-GST tested universe, and explicitly defines its “unmethylated” wording as mCH below the significance cutoff. The shared configuration classifies the direction of supported mCH changes by adjusted edgeR genotype logFC, which is appropriate for the test and can differ from the unadjusted group difference. The conversion-sensitive mCH models have already been addressed in [the primary EM-seq technical audit](../../investigations/noncg/technical.md).

In the newer §60_02 archive the focal 59 gene symbols include 32 GST-nearest gains and 27 losses. Their median control mCH is 1.87%. One has a point change greater than one percentage point in absolute value. By the earlier CG DMR tables, 40/59 have at least one significant CG form change (33 mCG and 35 hmCG). The focal mCH group therefore cannot be used to establish a group without DNA remodeling.

Section 60_02 excludes the mCH-only group from its three-group comparison. Its published gene-body relative H2AK119ub gain rates, 43/59 vs 5,917/11,704, reproduce (OR2.63). Including all GST+mCH-tested genes with finite H2AK119ub signal gives OR2.92 (43/59 vs 8,005/16,692). Restricting the comparison to the mCH-below-q group gives OR2.65 (43/59 vs 5,845/11,608). Among the focal GST directions separately, 25/32 GST-gain and 18/27 GST-loss genes have positive relative gene-body H2AK119ub. Significant nearest H2AK119ub peak gains occur at 17/25 and 8/24 with that peak measurement. This verifies the denominator conventions and confirms that the relative association remains visible after restricting the comparison. The 59 genes come from the same study and their mCH test remains conversion-sensitive.

[Newer handoff reproduction](emseq_handoff_audit.py) · [Focal summary](results/emseq_60_02_focal_summary.tsv) · [Background and direction sensitivities](results/emseq_60_02_denominator_sensitivity.tsv).
