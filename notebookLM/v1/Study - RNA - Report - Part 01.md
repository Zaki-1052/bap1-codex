# Nuclear RNA evidence for methylation-related mechanisms in Bap1 mutants

[Complete 24-library comparison](#complete-public-24-library-rna-analyses) · [Age and sample size audit](../../reviews/final/rna/README.md) · [Reproduction](#7-reproducing-the-completed-work). The historical assignments and smaller pilot subsets below document how the two early releases were distinguished. The final conclusions use the full deposited groups.

## Findings

The adult nuclear RNA data challenge the statement in the methylation paper outline that all three TET enzymes are expressed at lower levels following Bap1 loss. The established adult genotype comparison estimates a modest **increase in Tet1**, a smaller increase in Tet2, and a near-zero effect in Tet3. All three have genome-wide adjusted p-values above 0.05. Independent re-quantification already performed by Jai as part of TEtranscripts analysis, and our exact rerun of that count-based DESeq2 analysis, return the same effects. These results support the December 17 discussion's recollection of no statistically significant adult Tet genotype differences. They constrain a generalized loss of Tet RNA abundance. TET protein abundance, localization, cofactor availability and catalytic activity remain unmeasured.

Two additional methyltransferase effects emerge from the TEtranscripts gene counts. Dnmt1 increases by about 27%, and Dnmt3b decreases by about 49%, with low Dnmt3b nuclear transcript counts. Dnmt3a increases by about 11%, with a more uncertain estimate after genome-wide multiple testing. All three Dnmt symbols are absent from both established genotype workbooks. Their absence from an exported sheet cannot be interpreted as absence of expression.

The strongest transporter signal is decreased Slc2a3 (GLUT3) nuclear RNA. It is evident in both age groups, subject to the specific P11/P12 library version, and in the independently quantified adult gene counts. This establishes a metabolic candidate, possibly relevant to glucose transport and dehydroascorbate handling. Substantial Slc23a2 RNA lacks evidence of a decrease. Apparent Slc23a1 abundance in unstranded analyses largely reflects antisense signal, as direct strand-aware adult BAM counting subsequently shows (3 sense fragments across all 14 libraries).

![Candidate gene coefficients](figures/candidate_genotype_forest.png)

The gene-level Bap1 RNA reduction is modest because the experiment targets seven internal exons. Direct analysis of aligned adult RNA verifies the expected floxed-exon phenotype in **all seven mutant libraries**. It also shows a splice junction joining exon 5 to exon 13 in all seven mutant libraries and in none of the seven controls. Limited intact-exon signal persists in mutants, consistent with incomplete deletion in the bulk tissue or RNA contributed by unaffected nuclei.

![Bap1 floxed exons and junction](figures/bap1_deletion_rna.png)

Cell marker analysis suggests reduced relative adult granule-lineage RNA, early trends toward decreased maturation markers and increased cycling markers, and a strong Eomes decrease across ages. See [Cell-identity marker investigation](COMPOSITION.md). These patterns combine possible differences in cellular representation and transcriptional state. A separate cross-fitted developmental alignment analysis over about 9,300 historical autosomal genes finds a very weak negative adult genotype versus normal developmental RNA correlation after eliminating shared adult controls (median Pearson −.045, Spearman −.012). Some upregulated adult genes oppose normal maturation, with limited genome-wide alignment. See [developmental alignment](DEVELOPMENTAL_ALIGNMENT.md). The complete public early P11/P12 quantification is now finished and all ten deposited samples identify the TAD workbook version. It independently confirms an early Dnmt1 increase (+.361 log2 adjusted q=.00380), alongside modest positive Dnmt3a and negative Dnmt3b estimates with broader uncertainty. The complete adult public transcriptome quantification and adjusted joint age/genotype analyses are now also finished and preserve the main directions. DNMT1 increase is supported at both stages. DNMT3A has a consistent modest positive estimate at both stages, including a modest positive annotated long-form estimate, though its precision does not establish a large or isoform-specific transcriptional change. DNMT3B decreases with less precise exon-level estimates. The full cohort comparison is documented below.

## 1. Experimental design, public metadata and correspondence

The BAP1 manuscript in `repos/astra-sources/research/bap1-paper.md` (RNA-seq methods around lines 525–527, Figure 5 around lines 312–314) describes RNA extracted from isolated cerebellar nuclei, rRNA depletion, stranded total RNA library preparation, paired-end sequencing, STAR alignment to mm10 and DESeq2 analysis. Cerebellar nuclei are enriched for granule neurons. The samples contain other cell types and nuclear precursor RNA. They measure relative RNA abundance in the preparation, so they cannot directly establish enzyme concentration or cell-autonomous changes in granule neurons. Quantification to annotated spliced-transcript references enriches for exon-compatible RNA fragments, but a nuclear fragment contained within an annotated exon can originate from an incompletely spliced precursor. A diagnostic exon-exon junction establishes local splice structure only. None of these measures directly establishes an intact mature mRNA molecule, cytoplasmic abundance, or protein abundance.

Public NCBI BioProject [PRJNA1418631](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1418631) links to 24 RNA libraries, each with its own BioSample. The BioSample fields report these as individual animals sampled from cerebellum. They specify age, sex, date and an individual number. The source metadata agree with the repository's adult SRA-to-local-name list. See [public_rnaseq_biology.tsv](tables/public_rnaseq_biology.tsv), the [original BioSample records](tables/public_rnaseq_biosamples.xml) and [run file metadata](tables/public_rnaseq_runs.xml).

| Cohort | Controls | Mutants | Reported age (per genotype) | Sex (female/male) |
|---|---:|---:|---|---|
| Adult | 7 | 7 | P50 ×2, P82 ×2, P113 ×1, P122 ×1, P126 ×1 | control 2/5, mutant 2/5 |
| Early | 5 | 5 | P11 ×2, P12 ×3 | control 1/4, mutant 3/2 |

The adult cohort spans P50–P126. The shorthand “3 months” therefore describes an approximate mature stage, with considerable individual age variation. Adult age, sex, birth and collection dates are matched by genotype: each public RNAseqLateCtrlN and RNAseqLateMutN shares those metadata. This supports sensitivity analyses using a joint age/sex/collection/birth stratum. Individual litter membership is unspecified. Several animals share birth dates but the metadata alone cannot establish litter pairing.

The two early ages correspond to two collection dates. Each genotype contributes equal numbers of P11 and P12 samples. Sex is imbalanced between early genotypes, and sex-adjusted results are scientifically relevant. Three public early BioSamples use strain string `C57BL/6 x C57BL/7`, a designation needing laboratory confirmation before making a strain-specific claim.

The exact genotype allele and Cre status represented by each control label require the original breeding records. The archive descriptions refer to Math1 Bap1 control and mutant cerebella, and the lab's manuscript identifies the targeted granule lineage. Genomic comparison with other modalities should use cohort-level relationships unless animal correspondence is separately established.

### Original adult alignment QC

I recovered actual per-library fastp JSON and STAR Log.final.out/Log.out. For every adult sample, the raw public SRA spot count matches fastp prefiltering paired reads, and the retained fastp pairs match the STAR input count exactly. Fastp retains mean 98.97% of pairs in both groups (ranges 98.70–99.33%), mean raw Q30 .9528 in controls and .9529 in mutants. Adult original STAR uniquely mapped proportions average 55.42% and 55.59%, multi-mapped 1.04% and 1.03%, and unmapped-too-short 43.36% and 43.20% in controls and mutants. The overall genomic alignment rate is therefore moderate despite good read-base qualities; STAR's 'too short' category reflects insufficient aligned sequence under its settings, rather than necessarily short raw reads. No group-level difference in these major processing metrics appears. This provides context for lower exon-transcriptome Salmon mapping rates in nuclear RNA. The original TE BAMs were aligned from trimmed FASTQs, whereas the independent Salmon fit uses the deposited untrimmed pairs. [Per-library metrics and actual STAR final command](tables/adult_original_alignment_qc.tsv), generated by [adult_original_alignment_qc.py](adult_original_alignment_qc.py).

### Adult workbook correspondence

The adult workbook's old labels are `ctrl10,ctrl2,ctrl3,ctrl4,ctrl5,ctrl6,ctrl9` and matched mutant suffixes. The local SRA convention renumbers samples 1–7. I matched within-genotype residual expression profiles between the established workbook and the TE-based gene counts: retain unambiguous common gene symbols with mean normalized expression >50 in both sources, log₂(count+1), subtract each gene's genotype-specific mean within each source, and correlate replicate profiles. All 14 mappings are unique mutual-best matches over about 8,100 genes. Best correlations 0.766–0.882, the highest second-best 0.502, and concordant suffix order support a single cohort quantified twice. See [all mappings](tables/adult_workbook_te_library_matches.tsv) and the [control](tables/adult_workbook_te_ctrl_fingerprint_correlations.tsv)/[mutant](tables/adult_workbook_te_mut_fingerprint_correlations.tsv) correlation matrices.

| Workbook suffix (either genotype) | Public late suffix |
|---|---:|
| 2 | 1 |
| 3 | 2 |
| 4 | 3 |
| 5 | 4 |
| 6 | 5 |
| 9 | 6 |
| 10 | 7 |

These matches are computational evidence plus consistent repository/public records. They establish sample identity strongly without claiming independent biological replication between the workbook and TE result.

## 2. Which RNA workbooks apply?

- Adult established source `repos/mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx`. It is byte-identical to the adult inputs in `repos/mariner_hi-c/data/upstream/rna_seq`, `repos/emseq-repo/data/rnaseq`, and `/data2/rs_256/hic/cool/cooltools/mark_saddle/rnaseq_ref/Adult_BAP1_WT_KO_Results.xlsx`.
- Early TAD version `repos/mariner_hi-c/tads/young_timepoint_rna-seq-Bap1Math1paired_ctrl_mut_Results.xlsx`. The young upstream RNA source in the same repository is byte-identical.
- Early methylation version `repos/early-modality/data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx`. It is byte-identical to `/data2/rs_256/hic/cool/cooltools/mark_saddle/rnaseq_ref/BAP1_WT_KO_P12_Results_5ctrl5mut.xlsx` and is the input to early-modality's section 94 TET/SLC expression analysis.
- Control-only developmental comparison `/data2/rs_256/hic/cool/cooltools/mark_saddle/rnaseq_ref/Bap1Math1paired_adult_young_Results.xlsx`. Positive effect means young over adult control (verified via sample ratios).

The column called `ensembl_gene_id` contains mostly gene symbols plus 236 unversioned Ensembl-like labels in the adult sheet, 193 in the early TAD sheet, 210 in the early methylation sheet and 378 in the control age comparison. The extracted `gene_symbol` column preserves these exact original mixed labels. See [mixed label audit](tables/workbook_mixed_label_audit.tsv) and the [unambiguous vM10 annotation crosswalk](tables/workbook_gene_label_annotation.tsv) for direct stable-ID and symbol mappings. The Dnmt1/3a/3b symbols and their GENCODE vM10 stable IDs are all absent in these sheets. There are no duplicate symbol rows in each sheet named `Output`. The separately exported significant/up/down tabs are subsets. All Output rows have nonmissing adjusted p-values, so the sheets themselves are filtered results rather than complete original gene count matrices. The actual DESeq2 input and historical pre-filter criteria for these workbooks were not located. The paper's volcano threshold is FDR <0.05 and >1.5-fold (absolute effect).

I verified genotype effect direction against the normalized sample values. For all genes with absolute LFC >0.25, the workbook direction agrees with the arithmetic group mean difference (adult 5,633/5,633, early TAD 4,892/4,892, early methylation 5,063/5,063). Correlations between workbook LFC and log₂ ratios of group means exceed 0.998. The workbook sample mean equals baseMean nearly exactly except for two adult genes and one developmental-comparison gene, likely related to outlier replacement. No such discrepancy occurred in the specific methylation machinery genes. See [workbook audit](tables/workbook_audit.tsv).

| Workbook | Reported genes | q <0.05 up | q <0.05 down | q <0.05 and >1.5-fold up | q <0.05 and >1.5-fold down |
|---|---:|---:|---:|---:|---:|
| Adult | 16,572 | 830 | 1,297 | 295 | 671 |
| Early TAD | 15,220 | 410 | 1,032 | 177 | 583 |
| Early methylation | 15,704 | 536 | 1,096 | 223 | 578 |

The early versions use the same five controls (suffixes 1,2,4,5,8) and four same mutants (1,2,5,8). The fifth mutant is suffix 3 in the TAD workbook and suffix 6 in the methylation workbook. All 9 shared normalized count vectors agree exactly after a per-library multiplier of about 1.016–1.020, and all zero patterns agree. The two versions reflect one exchanged mutant sample and resulting changes to normalization and results. Their effects should be treated as sensitivity estimates, not independent biological replication.

A separate depth comparison favors the early TAD workbook as the deposited version. Under the sorted-suffix correspondence, inferred visible integer count totals divided by public read-pair totals are 0.540–0.560 for the five controls and 0.535–0.573 for the five TAD mutants. The same ordering in the early methylation workbook gives one outlying fraction 0.672 for old mutant 6, versus 0.560 for old mutant 5 assigned to that public library in the TAD version. Exhaustive depth-only assignments of five out of six possible mutants to the five public runs minimize deviation from the control median under the ordered TAD assignment (RMSE .0136). The two best assignments both omit mutant 6. The heuristic cannot resolve every sample identity because alignment and assignment fractions vary. I tested this inferred correspondence with the independent expression fingerprints below. [Depth comparison](tables/p12_sorted_depth_correspondence_clue.tsv), [exhaustive depth heuristic](tables/p12_mutant_depth_assignment_heuristic.tsv).

Independent sex-linked RNA evidence strengthens the early correspondence. The pre-defined Y markers Kdm5d, Eif2s3y, Uty and Ddx3y are expressed at high levels in males (median normalized >200, usually >600 in young), and near-zero in females. A threshold median ≥50 cleanly separates classes. All 14 matched adult workbook samples and 14 adult TE samples match public sex. Under sorted early suffix mapping, all 10 TAD samples agree with public sex, while the early methylation version mismatches two. Among exhaustive candidate assignments constrained by RNA-derived sex, the best read-depth match in each genotype is the ordered TAD assignment. Mutant depth RMSE .0136, versus .0388 for the next assignment. Control RMSE .0080, versus .0283 next. This jointly supports the ordered early TAD version as the public cohort. The subsequent analysis checks all ten deposited samples. [Sex-linked RNA QC](tables/workbook_sex_rna_checks.tsv), [sex-constrained depth assignments](tables/p12_sex_constrained_depth_assignments.tsv).

The first three independently quantified public mutants (public mutant 1, 3, 5) provide direct expression-fingerprint support for old mutants 1, 3, 8. Among all 24 eligible same-sex assignments, matching relative profiles across 8,410 high-abundance genes gives mean pair-contrast correlation .8058 for the ordered TAD candidate, compared with .7516 for the next assignment (old 1,2,8, incompatible with public read depths). Individual residual correlations are .760, .767 and .882. This confirms presence of the crucial exchanged TAD mutant 3 in the deposited cohort. The alternate version's mutant 6 is not required to explain these fingerprints. The partial matching [output](tables/p12_partial_fingerprint_3_libraries.tsv) and [code](match_partial_early_libraries.py) preserve the exact exploratory assignments. The next two completed public controls (Ctrl4 and Ctrl5) similarly match old ctrl5 and ctrl8, r=.704 across 8,523 genes versus .401 for the next assignment. [Five-library partial results](tables/p12_partial_fingerprint_5_libraries.tsv). Complete 10-library expression matching has now verified every ordered mapping: public Ctrl 1–5 corresponds to old ctrl1,2,4,5,8, and public Mut 1–5 to old mut1,2,3,5,8. The mean pairwise log-count contrast correlation is .799 for the best control assignment (8,475 genes), .792 for the best mutant assignment (8,991 genes), and the next best mutant assignment (substituting old mutant 6 for 8) is .693. Individual correlations for the ordered true candidate range .759–.870. This fully supports the TAD workbook version as the deposited cohort. See [all 10-library assignments](tables/p12_partial_fingerprint_10_libraries.tsv).

The original workbook labels mostly use newer mouse gene symbols than GENCODE vM10. The improved [stable-ID crosswalk](tables/workbook_gene_label_annotation_updated_symbols.tsv) uses the public NCBI mouse gene_info official symbols, synonyms and Ensembl stable cross-references to map old or updated names to the vM10 assembly annotation. Adult coverage improves by 922 exact updated official symbols (e.g. Scn2a→vM10 Scn2a1, Septin3→Sept3, Afdn→Mllt4), and 10 unique aliases. Twenty-six conflicting exact-symbol cases and one ambiguous synonym are left unresolved. Two mapped rows duplicate a stable ID and should be excluded or disambiguated when joining loci. The [mapping audit](tables/workbook_updated_mapping_audit.tsv) records all classes. The earlier vM10 symbol-only crosswalk remains preserved; use the updated crosswalk for locus-level integration.

Dnmt1/3a/3b, Cbln1, Neurod1, Cdh15 and Kmt2a/2c remain absent across both exact original labels and the updated crosswalk. The separate TE gene analysis contains substantial expression of many omitted genes. In a direct audit, 8025/24047 modeled TE genes (33.4%) have no corresponding adult workbook row, including 359/7009 protein-coding genes with TE baseMean≥100 (5.1%); 29/780 protein coding with TE baseMean≥1000 (3.7%). These percentages combine differences in original gene universe, model selection and annotation correspondence. Because the original unfiltered workbook DESeq2 input/configuration remains unavailable, the specific reason particular highly expressed genes were omitted is unresolved. For candidate genes missing from the workbook, and where complete gene coverage is important, use the independent ID-based count tables. [Coverage audit](tables/adult_workbook_release_coverage.tsv), [high-abundance omitted features](tables/adult_workbook_high_expression_missing_genes.tsv).

### Recovering the visible integer counts

The normalized workbook values lie on an exact positive grid within each library. Dividing each normalized sample value by its own smallest positive value yields integer counts to machine precision (maximum discrepancy <1.4×10⁻⁹). I preserve these as *inferred integer counts for visible rows*, under the ordinary DESeq2 sample-wise size factor assumption. The scale is identified by many values at the smallest step, particularly in adult. Between the two early versions, **all 136,980 integer values across nine common libraries and 15,220 genes agree exactly**. Across the early genotype and control-only age comparisons, every shared inferred control count matches (76,100 values for TAD, 78,520 for methylation). Adult genotype and age-only control grids agree in 115,878/115,885 shared values. Differences in seven adult cells should be preserved.

This establishes the feasibility of refitting these released genes. The complete unfiltered original feature input remains missing. Matrix files named `*_inferred_integer_counts.tsv`, the [grid audit](tables/workbook_inferred_size_factors.tsv), and [cross-source count overlap](tables/workbook_inferred_integer_overlap.tsv) preserve this evidence.

### Control-only developmental expression

The control-only age analysis already fit comparable control libraries jointly across both stages. It estimates positive LFC for young/adult. Tet1 is higher in young controls (LFC +0.943, q≈3.63×10⁻³²); Tet3 is higher in young controls (+0.241, q=.00152); Tet2 is lower in young controls (−0.446, q≈1.55×10⁻⁸). All three decrease with age if one simply plots the independent genotype-workbook baseMeans, as section 94 did. That plot compares mean expression across different stages and normalizations, with both genotypes represented. The control-only contrast is more appropriate for development and gives a substantively different Tet2 direction. Neither of these contrasts establishes a genotype effect within adult.

## 3. Candidate estimates and interpretation

All genotype effects below are log₂(mutant/control). Brackets are unadjusted 95% Wald intervals computed as LFC ±1.95996×SE from the reported DESeq2 statistics. These are per-gene intervals. The q-values are the historical genome-wide BH-adjusted p-values. Missing rows are marked NA.

### Adult tet/methylation candidates

| Gene | Workbook LFC [95% CI], q | TE count LFC [95% CI], q | TE age/sex-adjusted LFC, q |
|---|---|---|---|
| Tet1 | +.146 [.016,.276], .150 | +.143 [−.017,.303], .391 | +.147, .271 |
| Tet2 | +.053 [−.101,.206], .793 | +.059 [−.124,.241], .867 | +.057, .843 |
| Tet3 | +.005 [−.129,.140], .986 | −.004 [−.156,.148], .994 | −.004, .992 |
| Dnmt1 | NA | +.345 [.178,.512], .00135 | +.340, .0003 |
| Dnmt3a | NA | +.153 [.035,.270], .106 | +.156, .0839 |
| Dnmt3b | NA | −.976 [−1.491,−.461], .00445 | −1.009, .0081 |
| Bap1 | −.214 [−.401,−.028], .138 | −.205 [−.386,−.025], .196 | −.204, .2165 |
| Mecp2 | +.095 [−.051,.242], .525 | +.127 [−.039,.294], .513 | +.127, .347 |
| Slc23a1† | +.101 [−.229,.431], .823 | +.246 [−.179,.672], .676 | +.271, .590 |
| Slc23a2 | +.100 [.008,.192], .175 | +.099 [−.059,.257], .639 | +.096, .603 |
| Slc2a1 | −.021 [−.226,.184], .958 | +.168 [−.128,.464], .685 | +.173, .431 |
| Slc2a3 | −.758 [−.920,−.596], 4.18×10⁻¹⁸ | −.586 [−.795,−.377], 2.06×10⁻⁶ | −.587, 2.56×10⁻⁷ |

† Historical Slc23a1 results represent apparent gene counts. Direct strand-aware adult RNA coverage is negligible as shown below.

Use [workbook_candidates.tsv](tables/workbook_candidates.tsv), [adult_te_candidates.tsv](tables/adult_te_candidates.tsv), and [adult_te_age_sex_adjusted_candidates.tsv](tables/adult_te_age_sex_adjusted_candidates.tsv) for exact values, other genes, and replicate counts. Dnmt3b has TE baseMean 19.19 compared with 528.16 for Dnmt1 and 1,133.28 for Dnmt3a. Its fold change is large relative to its low abundance.

The original draft `Methylation-Paper.md` result 6 (line 53) states adult TET expression decreases. The December 17 conversation in `12-17-transcript.md`, lines 317–326, records Jai's recollection of no detectable adult genotype effects for the three genes. The adult estimates from the workbook and the separate count quantification substantively favor the latter. For Tet1, the workbook point estimate and nominal p=.027 favor a modest increase. No adult estimate suggests a large decrease. The intervals allow small decreases for Tet2 and Tet3, and other protein-level or localization effects remain possible.

### Early P11/P12

| Gene | Early TAD LFC [95% CI], q | Early methylation LFC [95% CI], q |
|---|---|---|
| Tet1 | +.348 [.204,.493], 8.06×10⁻⁵ | +.310 [.168,.453], .000497 |
| Tet2 | −.241 [−.421,−.062], .0762 | −.185 [−.320,−.051], .0618 |
| Tet3 | +.071 [−.062,.205], .604 | +.081 [−.052,.213], .545 |
| Dnmt1/3a/3b | NA | NA |
| Bap1 | −.123 [−.335,.090], .568 | −.178 [−.375,.020], .301 |
| Mecp2 | +.095 [−.090,.279], .623 | +.077 [−.103,.258], .709 |
| Slc23a1 | +.048 [−.252,.348], .907 | +.135 [−.127,.397], .632 |
| Slc23a2 | −.110 [−.302,.083], .573 | −.095 [−.281,.092], .640 |
| Slc2a1 | −.264 [−.592,.064], .378 | −.226 [−.542,.090], .451 |
| Slc2a3 | −.392 [−.672,−.112], .0597 | −.502 [−.771,−.234], .00446 |

The early Tet1 increase is robust to the exchanged mutant library. Early Tet2 decreases in both versions, with nominal p<.01 and BH q>0.05. A one-sample replacement changes the early Slc2a3 adjusted p-value appreciably while preserving its negative effect estimate. A direct genotype-by-stage exploratory DESeq2 interaction refit of the inferred integer grid for common genes gives adult-minus-early Tet2 effects +.294 (SE .118, q=.162) in TAD and +.235 (SE .105, q=.238) in methylation. Tet1 adult-minus-early is −.202 (SE .092, q=.260) or −.166 (SE .091, q=.402). Slc2a3 adult-minus-early is −.368 (SE .153, q=.194) or −.260 (SE .150, q=.444). The changing effect estimates deserve follow-up; these interaction fits are exploratory and omit covariates. They are also restricted to common released genes. The [24-library analysis](#complete-public-24-library-rna-analyses) below includes covariates and the complete deposited cohorts.

### Early covariate refit of the released subset

Using the inferred exact integer counts and original size factors for the released gene sets, I refit DESeq2 baseline, sex-adjusted, and (for TAD only) sex/collection-day-age-adjusted models. Sex is independently supported by the Y-gene QC in both early releases. The additional age model assumes the strongly supported, but provisionally inferred, public TAD identity mapping. The original genotype-only baseline log2 effects reproduce the workbook with correlation 0.9999973 (TAD) and 0.9999955 (alternate), median absolute discrepancy 2.3×10⁻⁵ / 4.2×10⁻⁵, respectively. Reconstructed FDR is limited to released genes and the subset dispersion refit.

Under the TAD sex+age model, Tet1 increases +.302 (SE .078, q=.00209), Tet2 decreases −.231 (SE .101, q=.149), Tet3 +.099 (SE .079, q=.577), and Slc2a3 −.376 (SE .096, q=.00180). The effects are consistent in direction with the previous results. The sex-adjusted alternate workbook also gives positive Tet1 +.275 (q=.011), negative Tet2 −.185 (q=.164), and negative Slc2a3 −.483 (q=.033) without unsupported age assignment. These fits strengthen the early Tet1 and Slc2a3 effects after sex/day sensitivity. The uncertainty in Tet2 remains appreciable. For Eomes and early maturation/cycling genes, see [COMPOSITION.md](COMPOSITION.md), where the sex/age adjustment substantially improves precision of the TAD marker scores. All results are in the files named p12_*_released_subset_genes.tsv, generated by [early_workbook_covariate_refit.R](early_workbook_covariate_refit.R).

### Public early RNA sensitivity using eight original-FASTQ libraries

![Candidate cross-quantification comparison](figures/salmon_candidate_validation.png)

While two early mutants are being converted from the verified public normalized SRA archives, I fit an explicit route/omitted-library sensitivity using the eight available original-submitted FASTQ libraries (all five early controls and three early mutants: public mutant 1,3,5). This is a deliberately partial sample analysis, not the primary full 5+5 cohort result. The two absent public mutants are public 2 (P12 female) and public 4 (P11 male). Both have original FASTQ metadata without exposed original-file URLs. The model adjusts age and sex, uses GENCODE vM10 Salmon transcript quantification of the original pairs, tximport average transcript length offsets, and DESeq2 on the modeled gene features. All eight raw input read counts match the public manifest, and all infer ISR library orientation. The reduced mutant count substantially limits precision.

| Candidate | Early original-only sex/age adjusted LFC | SE | BH q |
|---|---:|---:|---:|
| Dnmt1 | +.402 | .137 | .098 |
| Dnmt3a | +.137 | .119 | .925 |
| Dnmt3b | −1.000 | .432 | .308 |
| Tet1 | +.322 | .127 | .215 |
| Tet2 | −.336 | .176 | .541 |
| Tet3 | +.053 | .134 | .998 |
| Slc2a3 | −.426 | .156 | .147 |
| Slc23a2 | −.078 | .127 | .998 |
| Gclm | −.568 | .171 | .0361 |
| Eomes | −1.458 | .186 | 3.98×10⁻¹² |
| Mki67 | +.653 | .140 | .000384 |
| Grin2c | −.835 | .160 | 3.45×10⁻⁵ |

Stable-ID matching between the sex/day adjusted full historical TAD release and this independent original-only adjusted Salmon fit gives 10,507 common genes with both baseMeans ≥50. Genome-wide LFC Pearson r=.826 and Spearman ρ=.786, median absolute effect difference .072 log2. Of 1,594 genes with |LFC|≥.25 in both analyses, 1,580 agree direction; of 601 genes with |LFC|≥.5 in the historical analysis, 591 agree direction in the partial independent fit. This quantifies broad computational agreement despite differences in counting and two absent mutant libraries. [Agreement audit](tables/gene_quantification_agreement.tsv). The first independent early Dnmt estimates (in this incomplete cohort) have remarkably similar effect sizes and directions to adult Dnmt1/3a/3b in the complete adult TE/targeted count analyses. This raises the possibility that altered RNA abundance of these methyltransferases is already present at P11/P12. Their q-values are high in this partial cohort, so this cannot establish early genotype differences before inclusion of both remaining mutants. Independent early Eomes repression and the Mki67 increase/Grin2c decrease are well supported even in the partial cohort; the direction matches the sex/day-adjusted workbook state signatures. Gclm and Slc2a3 effects are also directionally concordant with the original early workbook. See the [unadjusted original-only gene results](tables/salmon_p12_original_only_unadjusted_genes.tsv), [age/sex-adjusted original-only results](tables/salmon_p12_original_only_adjusted_genes.tsv) and log [analyze_salmon_p12_original_only.log](logs/analyze_salmon_p12_original_only.log).

All five early public control libraries independently match the exact old control ordering (1,2,4,5,8) through expression fingerprints; the mean pair-contrast correlation of the best assignment is .799 vs .545 for the next. Three available early mutants match 1,3,8. This set includes the old mutant 3 that exists in the TAD workbook and is absent in the alternate release. The partial expression matching analysis therefore strongly corroborates the TAD cohort membership suggested by sex and depth evidence. This was the interim partial correspondence; the complete ten-library correspondence is now confirmed above.

The partial early Salmon analysis also aggregates complete coding transcript families. The two annotated full-length 908-aa Dnmt3a transcripts together estimate ~20–32 TPM per library, with the 689-aa short family at 0 TPM in 6/8 libraries and <1 TPM in the other two. The age/sex-adjusted long-family LFC is only +.066 (SE .134, q=.997), while other incomplete/alternative annotated Dnmt3a transcripts have +.298 (SE .233, q=.869). Thus the small total Dnmt3a effect cannot yet be assigned to DNMT3A1. Estimated Tet3 short 1668-aa abundance dominates full-length 1803-aa RNA (about 18–25 versus 2–4 TPM across these libraries); adjusted short-family LFC +.029 and long-family +.360 are imprecise. Fragment allocation between shared transcript exons is model-dependent and alternative short Tet1 is absent from the index. These results are provisional. The directly observed adult splice evidence remains a distinct, stronger basis for inferring detectable isoform-specific RNA. [Partial transcript group results](tables/salmon_p12_original_only_isoform_group_results.tsv) and [group abundance](tables/salmon_p12_original_only_isoform_groups_abundance.tsv), computed by [salmon_isoform_groups.R](salmon_isoform_groups.R).

Once a ninth library completed, I additionally fit a pre-specified leave-largest-depth-out model (5 control, 4 mutant), excluding only public SRR37101592 with 78.56 million pairs. This model estimates Dnmt1 +.358 (SE .109, q=.0297), Dnmt3a +.123 (SE .092, q=.737), Dnmt3b −.779 (SE .363, q=.304), Tet1 +.263, Tet2 −.276, Tet3 +.043, Slc2a3 −.329, Gclm −.494 (q=.0173), Eomes −1.390 (q≈8.74×10⁻¹⁷), Mki67 +.543 (q=.000857), and Grin2c −.779 (q=6.33×10⁻⁷). Direction and approximate magnitude agree with the original-only model. This adds one normalized-archive converted mutant and helps check the sensitivity to library availability. This was the nine-library sensitivity; the full 10-library result is now available below. [Nine-library sensitivity](tables/salmon_p12_no_largest_adjusted_genes.tsv).

### Completed independent P11/P12 RNA re-quantification (5 + 5)

All ten deposited libraries completed Salmon quantification with exact processed read-pair counts and ISR orientation. Five controls use the same historical suffixes 1,2,4,5,8; the five public mutants map uniquely to historical suffixes 1,2,3,5,8 (full TAD version). This holds both in the exhaustive pairwise fingerprint analysis and in a separate match of length-normalized genotype-centered expression profiles across common genes. The latter identifies all ten library matches as unique mutual best, with r=.577–.711 and next-best lower. See [p12_workbook_salmon_library_matches.tsv](tables/p12_workbook_salmon_library_matches.tsv). The alternate mut6 is absent from the deposited libraries. Thus the previous TAD sex/age-adjusted fit's metadata assignment is now independently confirmed.

The transcriptome analysis uses the existing GENCODE vM10 Salmon index and Salmon 1.10.1 with automatic library inference, selective alignment, sequence and GC bias corrections, and tximport + DESeq2 effective-length offsets. Eight samples use verified original public paired FASTQ files. Two mutants used normalized SRA archive conversion with exact complete paired spot verification, after archive MD5/internal validation. Original-only (5+3) and objective leave-highest-depth-out (5+4) sensitivity fits give consistent candidate directions. The full primary models use all five controls and all five mutants. Mean mapped exon-compatible fragments are 36.62% of raw pairs in controls and 40.71% in mutants, with overlapping individual ranges (32.81–40.13%, 32.82–47.39%). These library capture differences merit caution about nuclear RNA composition. Counts are corrected for relative library size and annotated effective length, but this does not guarantee the same biological RNA fraction is represented.

| Gene | Full early sex/age-adjusted LFC | 95% CI | BH q |
|---|---:|---:|---:|
| Dnmt1 | +.361 | [.177,.544] | .00380 |
| Dnmt3a | +.124 | [−.025,.273] | .495 |
| Dnmt3b | −.640 | [−1.317,.036] | .377 |
| Tet1 | +.265 | [.087,.443] | .0538 |
| Tet2 | −.302 | [−.583,−.021] | .264 |
| Tet3 | +.047 | [−.138,.233] | .929 |
| Slc2a3 | −.307 | [−.548,−.066] | .135 |
| Slc23a2 | −.067 | [−.224,.090] | .849 |
| Gclm | −.500 | [−.751,−.248] | .00333 |
| Eomes | −1.409 | [−1.670,−1.148] | 3.34×10⁻²³ |
| Mki67 | +.547 | [.318,.776] | .000150 |
| Grin2c | −.760 | [−.994,−.526] | 2.78×10⁻⁸ |

The unadjusted model estimates similar directions (Dnmt1 +.390, q=.00966; Dnmt3a +.126; Dnmt3b −.624; Tet1 +.325, q=.0345; Tet2 −.325). The original-only and high-depth-omitted models agree with these effect magnitudes. Consequently Dnmt1 is supported as an early and adult RNA abundance increase, while Dnmt3a remains a small positive estimate at both ages and Dnmt3b a negative estimate with greater uncertainty early. Adult abundance results are stronger for Dnmt3b. Neither early nor adult gene-level Tet RNA supports a coordinated loss. The full early quantification corroborates the directional historical Tet1 increase and Tet2 decrease, with differing genome-wide q-values when controlling age/sex and including the complete annotation-derived gene universe. Results remain relative nuclear transcriptome counts in the same animals as historical data.

Transcript-group analysis estimates the early complete long 908-aa Dnmt3a family at +.106 (SE .0967, q=.745); group baseMean ≈3946 fragments. The short 689-aa group has mean ≈6.7 fragments and highly imprecise or missing adjusted significance. Most estimated early Dnmt3a expression therefore supports the annotated long family, without an established genotype increase specific to that family. Tet3 1668-aa short-group RNA +.058 (SE .079, q=.875), while 1803-aa long group +.432 (SE .179, q=.156). This motivates a direct ratio comparison with mature samples; group-level differences in nominal significance alone do not prove isoform redistribution.

Complete early results [unadjusted](tables/salmon_p12_unadjusted_genes.tsv), [sex/age adjusted](tables/salmon_p12_adjusted_genes.tsv), [isoform group results](tables/salmon_p12_isoform_group_results.tsv), and [full sample fingerprint](tables/p12_partial_fingerprint_10_libraries.tsv) supersede the partial estimates for primary interpretation while preserving those as sensitivity.

