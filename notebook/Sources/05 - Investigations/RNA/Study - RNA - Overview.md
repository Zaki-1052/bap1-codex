# Nuclear RNA investigation

Primary questions: Does Bap1 loss decrease Tet expression, do Dnmt genes change, how reliable are the historical RNA contrasts, and can developmental or cellular-state alternatives explain relative RNA changes?

**Status:** Historical workbook audit, adult raw TE counts reproduction, metadata identity, adult strand-aware genomic counts, cell marker and developmental alignment analyses complete. Independent public exon-transcriptome Salmon quantification and validation of all 24 public RNA libraries complete, including stage-specific and adjusted joint genotype/age models. All public read-pair counts match processed counts and all libraries infer ISR. Historical early 9-library and 8-library sensitivities remain preserved and explicitly partial. All worker processes exited normally after final validation. See [checkpoint](checkpoint.md) for execution history, recovery guidance and scientific conclusions.

## Main findings

- Adult Tet1 modestly increases, Tet2 approximately increases or stays stable, Tet3 stays near zero. The historical workbook, adult TE/targeted count analysis, and public transcriptome quantification over the same libraries contradict a broad adult Tet RNA decrease.
- Adult Dnmt1 (+.34 log2) and Dnmt3a (+.15) have positive matched RNA differences in every 7/7 comparisons. Dnmt3b is consistently negative (~−1 log2) from sparse expression. All three missing from historical workbook but present in the original adult integer count analysis. Direct stranded gene-body fragment sensitivity corroborates these directions. Full early Salmon estimates are directionally comparable: Dnmt1 +.361 q=.00380, Dnmt3a +.124 q=.495, Dnmt3b −.640 q=.377. Adult Salmon +.316 q=.00388, Dnmt3a +.153 q=.378, Dnmt3b −.921 q=.229. Joint metadata-adjusted common genotype effect Dnmt1 +.331 q9.0e−8. This RNA increase is supported across ages; Dnmt3a remains a modest positive estimate and Dnmt3b negative with uncertainty.
- Slc2a3 decreases robustly. Adult Slc23a1 true sense RNA practically undetectable (only 3 sense fragments across 14 libraries; 3,878 antisense fragments, mostly at Paip2 overlap). Slc23a2 substantial sense RNA unchanged/slightly positive. Gclm also decreases at both ages, a redox/cofactor mechanism candidate that needs direct measurements.
- Adult floxed Bap1 exons 6–12 depleted in all mutants, exon5→13 splice junction detected in 7/7 mutants and 0/7 controls. Distinct RNA locus evidence of deletion.
- Public metadata revise approximate cohort ages: early P11/P12 and adult P50–P126, with adult age/sex/date strata balanced. The deposited early cohort is verified by full independent expression fingerprints to match the TAD workbook version with old mut3, rather than alternate early-modality mut6.
- Early RNA markers are consistent with reduced mature granule-associated transcription and increased cycling/precursor activity. Adult broad independent sorted-nucleus granule signature largely stable, qualifying targeted marker decreases. This is evidence of relative RNA marker patterns, not measured cell fractions.
- Genome-wide adult mutant RNA only weakly opposes normal control maturation when distinct adult controls build each effect. Some adult-up genes do oppose development. A broad adult transcriptional delay is insufficient as sole explanation.

## Read these first

- [Complete scientific report](REPORT.md)
- [Cell identity and maturation-marker analyses](COMPOSITION.md)
- [Adult genotype versus normal developmental RNA](DEVELOPMENTAL_ALIGNMENT.md)
- [Adult Bap1 deletion RNA figure](figures/bap1_deletion_rna.png)
- [Candidate gene comparison figure](figures/salmon_candidate_validation.png)
- [Individual adult genotype RNA differences](figures/adult_candidate_pair_robustness.png)
- [Early/adult marker signature comparison](figures/cell_marker_scores.png)
- [Disjoint-control developmental association figure](figures/rna_developmental_alignment.png)

## Integration inputs

- [Adult historical genotype effects](tables/adult_genes.tsv)
- [Early TAD genotype effects](tables/p12_tads_genes.tsv)
- [Early alternate methylation-workbook genotype effects](tables/p12_early_modality_genes.tsv)
- [Full public adult sex/age/date-adjusted independent quantification](tables/salmon_adult_adjusted_genes.tsv), [unadjusted](tables/salmon_adult_unadjusted_genes.tsv)
- [Joint metadata-adjusted common genotype effect](tables/salmon_joint_adjusted_common_genotype.tsv), [direct genotype-by-age interaction](tables/salmon_joint_adjusted_genotype_age_interaction.tsv)
- [All candidate quantification comparison](tables/all_candidate_quantifications.tsv), [public read-mapping/library QC](tables/public_salmon_qc.tsv)
- [Control age contrast](tables/young_vs_adult_ctrl_genes.tsv) positive young/adult
- [Updated stable Ensembl mapping for original mixed workbook labels](tables/workbook_gene_label_annotation_updated_symbols.tsv). Exclude conflicting, ambiguous, duplicate mapped IDs.
- [Adult full TE gene count results with genomic coordinates/strand/IDs](tables/adult_te_genes.tsv), [metadata-adjusted adult TE results](tables/adult_te_age_sex_adjusted_genes.tsv)
- [Complete early sex/age-adjusted independent quantification](tables/salmon_p12_adjusted_genes.tsv), [unadjusted](tables/salmon_p12_unadjusted_genes.tsv), [early original-only 8-library adjusted independent quantification](tables/salmon_p12_original_only_adjusted_genes.tsv), [early 9-library no-largest sensitivity](tables/salmon_p12_no_largest_adjusted_genes.tsv) — the two latter are sensitivity subsets.
- [GENCODE vM10 mm10 BED gene coordinates](tables/gencode_vM10_genes_bed_coordinates.tsv)
- [Verified adult public sample identity mapping](tables/adult_workbook_te_library_matches.tsv), [public biological metadata](tables/public_rnaseq_biology.tsv)
- [Gene-level adult developmental alignment stability across splits](tables/rna_developmental_alignment_gene_effects_updated_symbols.tsv)
- [Adult targeted strand-aware body/exon counts](tables/adult_targeted_gene_body_counts.tsv), [TET regulators and redox candidate effects](tables/tet_regulator_candidate_effects.tsv)

All lab RNA sources originate from bulk cerebellar nuclear preparations. External reference sorted-nucleus datasets support marker interpretation. Exon-compatible nuclear RNA may include precursor fragments, while a diagnostic junction establishes local splicing only. Workbook versus TE versus public Salmon quantification overlap in animals. They are computational sensitivity analyses, not independent cohort replication. The reports document precise methods and uncertainty. Input-source hash tables and small public metadata/reference results are preserved in tables; larger public RNA quantification outputs and reference inputs live under work/retained/rna.
