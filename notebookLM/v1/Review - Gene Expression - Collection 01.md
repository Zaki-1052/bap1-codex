# Review - Merged Genes - Overview

<!-- reviews/merged_genes/README.md -->
# Checking the unit of the H3K27me1 gene analysis

Using the [identified sources](../../investigations/polycomb/results/h3k27me1_sources.tsv), I [clustered](check.py) the 45,769 original RefSeq transcripts with bioframe 0.8.0. Every interval of the v2 DiffBind table matched one of the resulting unstranded unions. The BED coding span is empty for all and only the NR_ records. After removing chrM, 2,519/20,519 intervals have no coding span. Of those, 37 are among the 344 decreases and 4 among the 458 increases. [Verified counts](checked.tsv) · [Log](../../logs/me1_merged_recheck.log)

This agrees with the [delegate's reconstruction](../../investigations/polycomb/manuscript.md) and with the totals printed in the archived figure. The original plotting script is still unidentified. A label such as “20,519 merged RefSeq intervals” would describe this table more accurately than “protein coding genes”. The caveat is specific to the underlying table. This does not assess whether the locus examples illustrate real changes.


---

# Review - RNA - Overview

<!-- reviews/rna/README.md -->
# RNA input, direction and influence checks

The Dnmt1 increase survives omission of any individual animal. This comparison uses the same normalized counts as the [gene-level analysis](../../investigations/rna/REPORT.md). I fit a different model and interrogated its sensitivity to each sample. I also checked the transcript counts before normalization against their independently aggregated gene sums. Agreement between implementations does not add a biological cohort.

[All 16 candidates and both stages](influence.tsv) · [Code](recount.py) · [Checks and output](../../logs/rna_recount.log) · [Biological samples](../../investigations/rna/tables/public_rnaseq_biology.tsv) · [Source and reference hashes](../../investigations/rna/tables/core_input_checksums.tsv).

* Each of the 16 principal inputs and eight reference files matched its recorded size and SHA-256. I checked the SHA-256 of each of 24 Salmon quant.sf files and summed NumReads using the vM10 transcript-to-gene map. The estimated fragments for all 47,403 genes in the index match tximport within 10⁻⁶ in each library. The 48,440-row final annotation includes genes outside this index.
* I regressed log₂(normalized count + 0.5) on genotype at each age. The early model adjusts for sex and day, the adult model for five age, sex and date strata. I omitted one library at a time from each fit, holding the normalization fixed. Thus this measures influence on the location estimate. The t intervals are nominal, conditional on this model and normalization. The DESeq2 columns contain the primary results, including the multiple-testing adjustment.
* The Dnmt1 coefficients are +0.361 [0.177, 0.546] early and +0.315 [0.155, 0.475] in adults. Omit-one ranges are +0.250 to +0.418 and +0.261 to +0.369. The OLS adult Tet1, Tet2 and Tet3 effects are +0.129, +0.031 and +0.002. All three intervals include zero. Adult Dnmt3a retains a small positive estimate with wide uncertainty. The Eomes decreases are large at both ages, with no omitted-animal estimate closer to zero than −1.24. Slc2a3 is negative in every omission but its adjusted early DESeq2 q is .135. These are RNA results. The assay does not measure enzymatic activity.
* I inspected the seven PDF figures. I fixed a clipped marker caption and clarified the Bap1 exon result, regenerated and inspected those three plots from their source data. [Marker log](../../logs/rna_reference_clip.log) and [candidate and exon log](../../logs/rna_core_label.log). The original delegate outputs are preserved at revision 6fb0fb5. The RNA Markdown link test checked 161 local links.

From the workspace run `source research/code/activate.sh` and `"$PY" research/reviews/rna/recount.py` after [the complete RNA procedures](../../investigations/rna/REPORT.md). The raw files for the hash checks must be accessible at their manifest locations. Generate the marker plot with `"$PY" "$study/plot_reference_signatures.py" "$study/tables" "$study/figures"` after the [marker analysis](../../investigations/rna/COMPOSITION.md), where `study="$RESEARCH/investigations/rna"`.


---

# Review - Long Genes - Assessment

<!-- reviews/long_genes/assessment.md -->
# What the independent criticism changes

[Prompt](prompt.txt) · [Response](response.md) · [Full model record](answer.json) · [Invocation](../../logs/consult_long_genes.log). The launcher requested claude-opus-5-5. The call attributes all 7,901 reported output tokens to claude-opus-4-8, none to claude-opus-5-5. Zara had already accepted this route.

The strongest criticism is about cellular specificity. Adult cell mixtures that cannot explain combined modifications at ATAC centers may still move the separate modified forms in genes. This deserves a separate test. The assays do not support estimating DNA-pool composition directly from RNA or ATAC as the reviewer suggests. We do not have that animal-level pairing. I will use the available DNA references, constraints on feasible mixtures, split controls and alternative cell-type specificity measures. Even a failure of these models would not establish a within-cell mechanism.

I agree with demoting a claim of enhancer-specific contact loss **at the selected long genes**. This is what the held-out controls indicated. The enhancer-dense windows' self-preference is a different comparison. The selected programs also demonstrate why a similar H2AK119ub change does not identify the RNA response. Neither program identifies a Bap1-to-Brd4 pathway. Even though the group's RNA and DNA differences are substantial, a shared underlying change is possible.

The reviewer made an important numerical error. The ρ of −0.042 compares normal H3K27ac at P20 with the adult RNA genotype difference. It does **not** compare Δ5hmCG share with ΔRNA. In fact, in 1,316 other long genes with measurable intronic coverage, the latter correlation is +0.365 with DESeq2 exonic RNA and +0.488 with intronic count change ([direct correlations](../../investigations/long_genes/results/gradient_ranks.tsv)). The stronger claim that these two axes are orthogonal is unwarranted. Nor does an affine fit accounting for 37% of variation describe most of that variation. The impact of early vs late selection on directional reversals needs measurement.

The proposed maturation projection and the between-control comparison are well motivated. For a meaningful projection, estimate control maturation and the genotype effect in disjoint libraries and compare a pure rescaling of the maturation vector with an offset plus rescaling. Check whether projected effects agree for absolute levels of each form as well as their relative share. Examine composition and the measured sum separately, and avoid interpreting low-dimensional alignment as evidence of developmental delay in single cells. Between-batch control shifts are observable. They cannot exclude a genotype-specific calibration difference. The pending adult per-site counts matter here.

The [baseline analysis](../../investigations/long_genes/results/lab100_complete_baseline_gain.tsv) was running when I prepared the prompt. Using control DNA in one batch to predict response in the other, external reference information improves on sequence and a quadratic function of both baseline forms by 0.092 and 0.098 in held-out Q² for the share. Adding P20 acetylation alone improves Q² by 0.022 and 0.026. An independently measured ΔRNA, ΔPC1, ΔH3K27ac and ΔH2AK119ub panel helps further. There is strong spatial structure beyond the measured mean baseline. These comparisons cannot eliminate measurement error, tissue mixture or age effects. In particular, a uniform molecular effect within one cell type can become a strongly site-dependent change in bulk.
