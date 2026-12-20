# Review - Opus Audit - Meth Result4 - Overview

Source file: research/reviews/opus_audit/meth_result4/README.md
# Methylation Result 4: DMR genomic contexts and sex differences

Unit `meth_result4` (W3-04) of the Opus closing audit. Opus 5.5 delegate, December 19, 2026, 19:32–20:30 UTC. Writes went only to this folder and `work/scratch/opus_audit/meth_result4/`. No messages were sent. Lab data and repositories were read only. **The advisor tool was rate-limited at the planning step and could not be consulted; no independent review of this unit has happened yet.**

## Bottom line

- **The count claim survives.** Gene bodies, CpG shores and CpG shelves hold most called features under the lab's binomial model and under two pool-level models:
  - 5mC: 92.2% of lab calls (27,555/29,881); 94.5% of edgeR calls (19,882/21,044, autosomes).
  - 5hmC: 97.1% of lab calls (20,837/21,470); 98.2% of edgeR calls (17,609/17,933).
- **The counts mostly reflect how many features there are and how many CpG calls each carries.** They do not show that these contexts are especially responsive.
  - The three contexts overlap. 77% of shore 5mC calls and 80% of shelf 5mC calls lie inside tested gene bodies. 63% and 71% lie inside a gene body called in the same direction.
  - At matched information, gene bodies are called *less* often than shores and shelves. Gene bodies lead overall because 60.5% of them (12,172/20,109) sit in a top information decile that no other context reaches.
  - Shores are called about as often as information and baseline methylation predict (observed/expected 1.00 under the lab model, 0.91 under a pool model). Shelves exceed the prediction (1.36, 1.70). Promoters (0.55, 0.37) and TSS regions (0.42, 0.23) fall short.
- **The binomial model overstates call fractions in every context, most for short features.**
  - 5mC, autosomes, lab → edgeR QL with sex and batch: gene bodies 52.6% → 41.6%, shores 30.8% → 19.5%, shelves 24.3% → 18.9%, promoters 8.6% → 4.6%, CpG islands 4.8% → 1.9%, TSS 1.4% → 0.7%.
- **CpG islands and TSS regions are measured on a small, coverage-selected minority of CpGs.**
  - 6,815/15,539 autosomal islands (43.9%) and 7,002/20,593 TSS regions (34.0%) have no CpG with mean depth ≥10. They are absent from the tested denominators.
  - Inside tested islands, only 16.4% of reference CpGs are used (98,834/602,208).
  - The low island and TSS DMR counts therefore cannot be read as "little change at CpG islands".
- **The sex difference is an X-chromosome effect.**
  - The section 85 PCA reproduces exactly: 5mC PC1 42.6%, PC2 11.8%; 5hmC PC1 48.8%, PC2 11.1%. PC2 correlates with sex at r = −0.92 and −0.95.
  - It includes 869 chrX genes. Removing chrX and chrY makes 5mC PC2 unrelated to sex (r = 0.01).
  - On autosomes, sex ranks 18–34 of the 35 balanced 4 v 4 relabelings in every context and mark. Genotype ranks 1 in all of them. On chrX, sex ranks 1 in all 12 context × mark combinations.
  - Pool-level autosomal sex tests return no more calls than null interaction contrasts. The one exception is a handful of CpG islands (13–45 calls, against 4–12 for null contrasts).
  - "Sex differences are observed for both 5mC and 5hmC" should be restated as X-linked (X inactivation and dosage). This also removes the conflict with the Methods sentence "None of the main findings … varied by sex".
- **Sex chromosomes are not excluded anywhere.**
  - chrX and chrY features enter the lab DMR counts and BH families: 252 gene, 124 shore and 84 shelf 5mC calls on chrX.
  - They also enter the section 85 PCA, where chrX drives PC2.
  - chrY contains pseudoautosomal shores and islands with female coverage, and two non-PAR genes (Kdm5d, Uty) covered in females, presumably by reads from their X homologs.

[Figure](figures/result4_audit.pdf) ([PNG](figures/result4_audit.png)) · [Context table](results/context_summary.tsv) · [Pool models](results/pool_models.tsv.gz) · [Sex calibration](results/sex_calibration.tsv) · [35 relabelings](results/relabeling_35.tsv) · [PCA checks](results/pca_checks.tsv)

![Result 4 audit](figures/result4_audit.png)

## The claim

`repos/astra-sources/research/Methylation-Paper.md`, Results item 4 (lines 41–45):

> **Most 5mC and 5hmC DMRs occur in gene bodies, CpG Shores, and CpG shelves.**
> * DMR heatmap per context
> * Sex differences are observed for both 5mC and 5hmC, regardless of mutant or control status.
>   * PCA

The Methods of the same draft (line 85) say: "None of the main findings in this work varied by sex in the tissues we examined."

The producing code is in `repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections/`:

- `section_03_dmr_statistics.R`: Figure 03a, significant 5mC features by region. It counts `region_dmrs` from `_shared_config.R`. Gene bodies are deduplicated by gene name, keeping the lowest q.
- `section_85_qc_pca_sex.R`: `prcomp(scale.=TRUE)` on the gene-body regional-fraction extract, all chromosomes, with row-mean imputation of NAs.
- `section_08_enrichment.R`: GO and KEGG enrichment of hypermethylated genes with no `universe` argument.

I did not find the "DMR heatmap per context" panel among the section outputs on EC2 (`plots/visualizations/`). No lab script tests sex at the feature level.

## Inputs (read only)

- DMR calls: `modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.{genes,promoters,tss_region,cpg_islands,cpg_shores,cpg_shelves}.annotation/DMR_*/DMR_{mc,hmc}_control__mutant_*.bed`. These are the six folders named in `_shared_config.R`.
  - Commands, from each `modality_metadata_*.json`: `modality dmr call --covariates sex batch --filter-context-depth 10`, modality 1.0.0. This is the binomial model without overdispersion that Astra reconstructed in `investigations/assay_model/`.
- Annotation BEDs: `modality/mm10/gencode.vM25.mouse.*.annotation.bed.gz`.
- Sample metadata: `modality/metadata.tsv`. Eight pools in a full 2 × 2 × 2 design: genotype × sex × batch, one pool of three mice per cell.
- Exact per-CpG adult counts: `repos/quant_CG_adult/*.genome.modc_quant.tsv.gz`, via Astra's packed autosomal matrices `work/retained/quant/adult/chr*.npz` and grid `work/retained/cg/chr*.npz`. chrX and chrY were read directly with Tabix.
- Lab PCA input: `genes.annotation/Extract_20260402_190326/Extract_{mc,hmc}_regional-frac_20260402_190326.tsv.gz`.

## What I did

| Step | Script | Log |
|---|---|---|
| Exact per-pool counts for all 126,158 tested features. Each is checked against the archived BED (sites, coverage, both group differences). | [code/counts.py](code/counts.py) | [logs/counts.log](logs/counts.log), [failed first attempt](logs/counts_attempt1_failed.log) |
| Pool-level genotype tests (edgeR QL paired counts; limma on arcsine and percentage fractions). Sex calibration against interaction pseudo-factors. | [code/models.R](code/models.R) | [logs/models.log](logs/models.log) |
| Context summary, information-adjusted expected calls, overlap, orthogonal contrasts, 35-split relabeling, PCA replication | [code/analysis.py](code/analysis.py) | [logs/analysis.log](logs/analysis.log) |
| Autosomal sex hits (unmoderated OLS, 4 df) and chrY rows | [code/sex_details.py](code/sex_details.py) | [logs/sex_details.log](logs/sex_details.log) |
| Which annotated features were never tested, and why | [code/untested.py](code/untested.py) | [logs/untested.log](logs/untested.log) |
| Agreement with Astra's independent gene models; CpG use; three-context shares | [code/crosscheck.py](code/crosscheck.py) | [logs/crosscheck.log](logs/crosscheck.log) |
| Autosomal CpG-island sex hits under limma | [code/cgi_sex.R](code/cgi_sex.R) | [logs/cgi_sex.log](logs/cgi_sex.log) |
| Section 08 GO background check | [code/go_check.R](code/go_check.R), [code/go_full.R](code/go_full.R) | [logs/go_check.log](logs/go_check.log), [logs/go_full.log](logs/go_full.log) |
| Figure | [code/figure.py](code/figure.py) | [logs/figure.log](logs/figure.log) |

The site rule reproduces modality's depth filter. A CpG is used if the mean of (modC + C) over the 8 pools is ≥10. A feature contains a CpG if BED Start ≤ pos₀ < End.

**Reproduction.**
- Site counts match for 99.96% of features. The mismatches are 62 genes, 7 shores, 4 shelves, 4 promoters, 2 islands and 2 TSS regions ([count_check.tsv](results/count_check.tsv)).
- Median absolute error in either group difference is 0 in every context. The 99th percentile is ≤0.07 percentage points (pp).
- The residual differences come from the newer count export, which Astra documented as differing slightly from the original gene release in 4 of 8 libraries (`investigations/counts/versions.md`).
- My gene-body edgeR, arcsine and percent models reproduce Astra's independent run on the same counts exactly ([crosscheck_astra_genes.tsv](results/crosscheck_astra_genes.tsv)). All 9 mark × method combinations give the same call sets, with 0 disagreements in 20,109 genes, for example 8,366 edgeR 5mC calls.

## Results

### 1. Per-context table (autosomes unless stated)

All numbers come from [results/context_summary.tsv](results/context_summary.tsv). "Lab" uses the archived binomial p-values with BH redone on autosomes only. The archived all-chromosome q-values give 10,789, 9,842, 6,924, 1,692, 442 and 192 5mC calls, matching Figure 03a; the gene count is 10,775 after the figure's name-deduplication. edgeR QL is a paired success/other count model with sex and batch, one sample term per pair (Chen et al. 2017). asin is limma on arcsine-square-root pool fractions, robust eBayes with a trend in log10 CpGs. BH is applied within context × mark.

| | Gene bodies | Shores | Shelves | Promoters | CpG islands | TSS ±200 bp |
|---|---:|---:|---:|---:|---:|---:|
| Annotated (autosomes) | 20,593 | 32,960 | 29,014 | 20,593 | 15,539 | 20,593 |
| Tested (autosomes; + chrX, chrY) | 20,109 (+869, +13) | 31,668 (+904, +9) | 28,246 (+843, +5) | 19,614 (+801, +2) | 8,724 (+183, +3) | 13,591 (+574) |
| CpGs used | 8,267,872 | 698,722 | 499,589 | 222,465 | 98,834 | 74,201 |
| Median CpGs per feature | 167 | 21 | 17 | 10 | 8 | 4 |
| Median width (bp) | 18,366 | 2,000 | 2,000 | 1,000 | 556 | 400 |
| Median depth per CpG per pool | 19.6 | 18.2 | 19.7 | 18.1 | 11.9 | 14.4 |
| Median CpG calls per feature (8 pools) | 25,588 | 3,160 | 2,589 | 1,467 | 755 | 505 |
| Median control 5mC / 5hmC (%) | 71.6 / 10.3 | 41.3 / 12.3 | 72.4 / 11.4 | 37.3 / 7.1 | 0.0 / 0.0 | 10.6 / 1.4 |
| **5mC called, lab binomial** | 10,568 (52.6%) | 9,753 (30.8%) | 6,875 (24.3%) | 1,681 (8.6%) | 423 (4.8%) | 187 (1.4%) |
| **5mC called, edgeR QL** | 8,366 (41.6%) | 6,185 (19.5%) | 5,331 (18.9%) | 903 (4.6%) | 164 (1.9%) | 95 (0.7%) |
| 5mC called, limma asin | 8,371 (41.6%) | 5,710 (18.0%) | 4,999 (17.7%) | 766 (3.9%) | 197 (2.3%) | 79 (0.6%) |
| 5mC increases among edgeR calls | 6,270 | 4,291 | 4,573 | 532 | 32 | 37 |
| **5hmC called, lab binomial** | 11,166 (55.5%) | 4,275 (13.5%) | 4,993 (17.7%) | 437 (2.2%) | 168 (1.9%) | 31 (0.2%) |
| **5hmC called, edgeR QL** | 10,458 (52.0%) | 2,913 (9.2%) | 4,238 (15.0%) | 253 (1.3%) | 52 (0.6%) | 19 (0.1%) |
| 5hmC called, limma asin | 10,375 (51.6%) | 2,697 (8.5%) | 3,709 (13.1%) | 200 (1.0%) | 140 (1.6%) | 26 (0.2%) |
| Median pool SE / binomial SE, 5mC | 1.26 | 1.12 | 1.07 | 1.03 | 1.20 | 1.04 |

The binomial model sums thousands of CpG calls per gene. Its standard error falls with the number of calls; the pool-level standard error does not. For the median gene the pool SE is 1.26 times the binomial SE (dispersion about 1.6). For short features the two are close, about 1.0–1.1. The median minimum detectable 5mC difference (α = .001, 80% power) is 2.3 pp under the binomial and 3.6 pp at pool level for genes, and 6.5 against 10.5 pp for shores.

### 2. Is the shore and shelf count just coverage and feature size?

**Information-adjusted expectation** ([observed_expected.tsv](results/observed_expected.tsv)). I fit one logistic model over all autosomal features of all six contexts: call ~ B-spline(log10 total CpG calls, 5 df) + B-spline(control fraction, 5 df), with no context term. I then summed the fitted probabilities per context.

| 5mC | Gene bodies | Shores | Shelves | Promoters | CpG islands | TSS |
|---|---:|---:|---:|---:|---:|---:|
| Lab calls: observed / expected | 10,568 / 10,707 (0.99) | 9,753 / 9,790 (1.00) | 6,875 / 5,057 (1.36) | 1,681 / 3,072 (0.55) | 423 / 419 (1.01) | 187 / 443 (0.42) |
| Pool (asin) calls: observed / expected | 8,371 / 8,173 (1.02) | 5,710 / 6,280 (0.91) | 4,999 / 2,936 (1.70) | 766 / 2,087 (0.37) | 197 / 296 (0.67) | 79 / 350 (0.23) |

For 5hmC the pattern is similar: shores 0.85 and 0.76, shelves 1.28 and 1.34, promoters 0.43 and 0.27.

Gene bodies' ratio is near 1 almost by construction. They occupy an information range no short feature reaches, so the spline fits them alone. The informative comparison is among the short features.

**Matched information** ([stratified_by_information.tsv](results/stratified_by_information.tsv); figure panel C). Within pooled deciles of log10 total calls, 5mC call rates (lab / edgeR) are:

| Information decile | Gene bodies | Shores | Shelves |
|---|---|---|---|
| 5 | 21.4 / 15.4% (345 genes) | 30.0 / 18.1% (4,723) | 25.3 / 18.7% (4,848) |
| 7 | 21.7 / 14.7% (728 genes) | 36.6 / 19.5% | 30.5 / 20.3% |

Promoters stay at 2–6% (edgeR) at every level of information. Gene bodies reach 54.6% (edgeR) only in the top decile, which holds 12,172 of the 20,109 genes and almost no other feature.

**Effect sizes against pool noise** ([context_summary.tsv](results/context_summary.tsv), [orthogonal_contrasts.tsv](results/orthogonal_contrasts.tsv)). In this balanced 2³ design, the genotype contrast and the four interaction contrasts (G×S, G×B, B×S, G×B×S) have the same sampling variance under exchangeable pool noise. The interaction contrasts therefore give a model-free reference.

| Fraction of features with \|Δ5mC\| ≥ 5 pp (genotype vs null) | Fraction | Excess |
|---|---|---:|
| Gene bodies | 8.4% vs 0.75% | 7.6 points |
| Shores | 21.5% vs 2.7% | 18.8 points |
| Shelves | 21.2% vs 2.9% | 18.3 points |
| Promoters | 17.2% vs 7.7% | 9.5 points |
| CpG islands | 6.9% vs 3.0% | 3.9 points |
| TSS | 17.0% vs 13.0% | 4.1 points |

By this measure, shores and shelves carry the most large changes per feature. Gene bodies average over tens of kilobases, which dilutes their changes.

**Overlap** ([context_overlap.tsv](results/context_overlap.tsv)). The contexts are not disjoint:

- 70.1% of tested shores and 62.3% of shelves overlap a tested gene body.
- Of lab 5mC calls, 77.0% of shore calls and 80.3% of shelf calls lie in gene bodies. 62.7% and 71.1% lie inside a gene body called in the same direction. The pool model gives 63.7% and 71.7%.
- 5hmC is similar: 61.9% and 72.5%.

Summing calls across contexts therefore counts much of the same gene-body methylation change two or three times.

**Annotation duplicates.** The shore and shelf BEDs contain 993 and 464 extra rows with identical coordinates. These carry 144 and 72 extra lab 5mC calls. A further 3,227 shores and 2,310 shelves overlap another row of the same context, because shores of nearby islands overlap.

### 3. CpG islands and TSS regions are mostly unmeasured

([annotated_vs_tested_summary.tsv](results/annotated_vs_tested_summary.tsv), [cpg_use_by_context.tsv](results/cpg_use_by_context.tsv))

A feature is tested if and only if it contains at least one CpG passing the depth rule. This holds for every feature in all six contexts.

- **CpG islands.** 6,815/15,539 autosomal islands have none, with a median CpG depth of 4.8 per pool. In tested islands the median depth is 6.9. Only 8 of a median 53 CpGs are used, and 98,834 of 602,208 reference CpGs overall (16.4%).
- **TSS regions.** 7,002/20,593 have no CpG passing. Tested TSS regions use 33.1% of their CpGs.
- **Gene bodies, shores and shelves.** These use 80.6%, 73.0% and 86.1% of their CpGs.
- **The CpGs that are measured.** In islands they are essentially unmethylated: median control 5mC 0.0%.

The island and TSS rows of Figure 03a describe a coverage-selected minority of CpGs, probably the less CpG-dense edges. Whether evoC library GC bias causes the dropout is not established here. They cannot support a statement that islands or TSSs change little.

### 4. Sex differences

**PCA replication** ([pca_checks.tsv](results/pca_checks.tsv); figure panels D–E).

| Input | 5mC PC1 | 5mC PC2 | 5hmC PC2 |
|---|---|---|---|
| Lab procedure, 20,969 genes, all chromosomes | 42.64% (r with genotype 0.99) | 11.82% (r with sex −0.92) | 11.10% (r with sex −0.95) |
| Autosomes only, 20,087 genes | 44.06% | 11.38% (sex 0.01; batch −0.76, G×S 0.57) | 9.35% (sex −0.51; G×S 0.57, G×B×S −0.43) |
| chrX only, 869 genes | 61.8% (sex 0.99) | | |

The lab figure reports 5mC 42.6%/11.8% and 5hmC 48.8%/11.1%; the lab-procedure row reproduces them.

- In the lab PCA, chrX genes are 4.1% of features but carry 18.6% (5mC) and 23.6% (5hmC) of PC2 squared loadings.
- chrY contributes nothing. Its 154 extract rows are NA in females except 2, which are imputed to the male mean.
- After autosomes alone, PC2 and PC3 explain about 9–11% each. That is close to the 9.6% expected if the variance left after genotype were spread evenly over 6 components.
- The exact-count PCAs per context agree ([pca_exact_by_context.tsv](results/pca_exact_by_context.tsv)). On chrX, PC1 is sex (r 0.95–1.00) in every context. On autosomes, PC1 is genotype (r 0.93–1.00) and no PC aligns with sex above |r| = 0.72.

**Exact relabeling** ([relabeling_35.tsv](results/relabeling_35.tsv); panel F). I enumerated all 35 balanced 4 v 4 splits of the 8 pools and ranked each by the mean squared contrast over features. I repeated this with each pool's genome-wide median offset removed and with the share of features at |contrast| ≥ 2 pp.

| Region | Sex rank | Batch rank | Genotype rank |
|---|---|---|---|
| Autosomes | 18–34 of 35 in all 6 contexts × 2 marks × 3 statistics | 18–34 | 1 everywhere |
| chrX | 1 everywhere | 18–35 | 10–31 by mean square |

For example, in autosomal gene 5mC the rms contrast is 1.26 pp for sex against 1.21–1.25 pp for the four interaction contrasts, and 3.00 pp for genotype. On chrX it is 9.91 pp for sex.

**Pool-level sex tests** ([sex_calibration.tsv](results/sex_calibration.tsv), [sex_autosomal_ols.tsv](results/sex_autosomal_ols.tsv)). With limma on arcsine fractions and design [1, G, B, S, X], the sex coefficient S and an interaction pseudo-factor X have the same null distribution.

On autosomes, S yields:

| Context and mark | S calls | X calls |
|---|---|---|
| Gene 5mC | 1–4 | 0 |
| Gene 5hmC | 0 | 0–2 |
| Shores 5mC | 2 | 0 |
| Shelves (both marks) | 0 | 0–1 |
| Promoters | 0–1 | 0 |
| TSS 5mC | 5–9 | 0–2 |
| CpG island 5mC | **42–45** | 4–12 |

The CpG-island exception:

- An unmoderated OLS with 4 residual df finds no excess of small sex p-values in any autosomal context. For example, gene 5mC has 14 p < .001 against 20.1 expected, and island 5mC has 1 against 8.7.
- A 4-df limma fit calls 13 of 4,825 variable autosomal islands ([cgi_sex_limma_hits.tsv](results/cgi_sex_limma_hits.tsv)). These islands are intermediately methylated (median 61.5% 5mC) and differ by 7–23 pp between sexes.

This is weak, model-dependent evidence that a few dozen autosomal islands may differ by sex. It is not a genome-wide sex effect.

On chrX, sex calls are 578–613 of 869 genes (5mC) and 660–662 (5hmC), against 0–19 for the null contrasts. This is expected from X inactivation and dosage. The genotype × sex contrast on chrX is close to the other interactions: rms 2.34 vs 1.90–2.08 pp for 5mC, 1.07 vs 0.92–1.06 pp for 5hmC. In the calibration fits it gives at most 19 of 869 chrX gene 5mC calls. A small genotype × sex interaction on chrX therefore cannot be excluded. The X-linked sex difference is otherwise similar in both genotypes, which is the only part of "regardless of mutant or control status" the data support.

### 5. Handling of sex chromosomes

- **Lab DMR counts.** Neither modality nor the R sections exclude chrX or chrY. Figure 03a includes 252 chrX and 0 chrY gene 5mC calls, 124 chrX shore calls, 84 chrX and 2 chrY shelf calls, and 18 chrX and 1 chrY island calls.
- **BH families.** These include chrX and chrY. Redoing BH on autosomes changes the per-context fractions by under 1 point (gene bodies 51.4% all chromosomes vs 52.6% autosomes).
- **Sex covariate on chrX.** The covariate absorbs the mean sex difference. The genotype estimate on chrX averages hemizygous male X with female Xa plus Xi. That is defensible but should be reported separately from autosomes.
- **chrY rows** ([chrY_rows.tsv](results/chrY_rows.tsv)):
  - All chrY shores, shelves and islands lie at 90.74–90.83 Mb, in the pseudoautosomal region. Females have thousands of calls there.
  - The chrY calls in Figure 03a are of this kind: shelf 5mC q = .020 (two overlapping rows with identical counts), island 5mC q = .026, island 5hmC q = .0037 and 2.1 × 10⁻⁹.
  - Of the 13 Y genes, 11 have 0 female calls. Kdm5d (11 female calls) and Uty (175) are covered in females, presumably by reads from their X homologs. None is called.
- **Section 85 PCA.** Includes chrX (the source of PC2) and 154 chrY extract rows (inert after imputation).

### 6. Cre-linked haplotype block, chr8 30–43 Mb

([context_summary.tsv](results/context_summary.tsv), columns `*_cre_block_*`)

Features in the block listed in `tads/cre_artifact_blacklist.bed` are called about twice as often as elsewhere. Under edgeR 5mC:

| Context | In block | Elsewhere |
|---|---|---|
| Genes | 73.6% of 53 | 41.5% |
| Shores | 34.9% of 86 | 18.0% |
| Shelves | 33.7% of 86 | 17.6% |

The block is genotype-linked in this colony, so sequence differences could contribute. The numbers are too small to change any context total. The block is not excluded in the lab counts.

### 7. Section 08 GO enrichment background

See [go_summary.tsv](results/go_summary.tsv), [go_top_terms.tsv](results/go_top_terms.tsv), [full tables](results/go_bp_lab_hyper_tested_universe.tsv), [code/go_check.R](code/go_check.R), [code/go_full.R](code/go_full.R) and logs [go_check.log](logs/go_check.log) and [go_full.log](logs/go_full.log).

Section 08 runs `enrichGO` on hypermethylated genes with no `universe`. The background is then every annotated gene in org.Mm.eg.db, about 28,900 with BP terms, although only covered protein-coding genes were tested.

I used autosomal lab hyper genes: 7,117 symbols that map to Entrez IDs, 6,898 with BP terms.

| Analysis | Significant BP terms |
|---|---:|
| Default background, as section 08 | 2,749 (the archived lab table, all chromosomes, has 2,709) |
| Universe = the 18,048 tested genes | 732 |
| edgeR pool-level hyper genes (6,039), tested universe | 700 |
| 12 random sets of 7,117 tested genes, matched to the hyper set on deciles of log10 CpG calls, tested universe | 0, 0, 0, 0, 0, 1, 2, 0, 6, 0, 0, 0 |
| 3 of those random sets, default background | 3,334, 3,415, 3,498 |

The default background therefore inflates the term count about 3.8-fold. Any set of well-covered tested genes gives thousands of "significant" terms against it.

The enrichment itself is not an information artifact. All 15 top lab terms remain significant with the tested universe and with edgeR calls, and none is significant in any matched random set. Those terms are RNA splicing, Golgi vesicle transport, ribonucleoprotein biogenesis, macroautophagy, endosomal and nuclear transport, protein polyubiquitination and vesicle-mediated transport in synapse.

51 of the 732 tested-universe terms match synap/neuron/axon/dendrite/neurotransmitter, mostly the synaptic vesicle cycle. The rest are general cellular processes of broadly expressed genes. The binomial call probability for genes rises from 10.4% in the lowest information decile to 47–54% in the top three ([go_check.log](logs/go_check.log)), so call sets favour long, well-covered genes. The matched sets control for that.

## Findings

| ID | Severity | Finding |
|---|---|---|
| R4-1 | major | The "most DMRs in gene bodies, shores, shelves" ordering survives pool-level models, but its interpretation changes. The counts follow feature number and calls per feature. Shores and shelves largely re-count gene-body changes (63–72% sit in a same-direction called gene). At matched information, gene bodies are called less often than shores and shelves. |
| R4-2 | major | The binomial call fractions in Figure 03a overstate per-context rates. 5mC, autosomes: shores 30.8% → 19.5%, promoters 8.6% → 4.6%, islands 4.8% → 1.9%, TSS 1.4% → 0.7%, genes 52.6% → 41.6% (edgeR QL). 5mC falls by more than 20% in every context. 5hmC falls by 32–69% in shores, promoters, islands and TSS, but only 6% in gene bodies and 15% in shelves. |
| R4-3 | major | CpG islands and TSS regions are mostly unmeasured by evoC at depth ≥10. 43.9% of islands and 34.0% of TSS regions are untested, and only 16.4% of CpGs in tested islands are used. Their low DMR counts are not evidence of little change. |
| R4-4 | major | "Sex differences observed for both 5mC and 5hmC" is a chrX effect. Autosomes show no sex structure (35-split rank 18–34; pool-level sex calls at null level except a few dozen islands). The PCA panel's PC2 disappears without chrX. |
| R4-5 | minor | chrX and chrY are included in DMR counts, BH families and the PCA without separate reporting. chrY calls in Figure 03a are pseudoautosomal features. |
| R4-6 | minor | The shore and shelf annotations contain 993 and 464 duplicate rows (144 and 72 extra 5mC calls) and thousands of within-context overlaps. |
| R4-7 | note | The Cre-linked chr8 30–43 Mb block has about twice the genome call rate. It is not excluded. |
| R4-9 | minor | Section 08 GO uses no universe, which inflates significant BP terms from 732 to 2,749. Information-matched random tested genes give 3,334–3,498 terms against that background. The top terms survive a tested universe and information matching. They are general cellular and trafficking processes plus synaptic vesicle cycling (51/732 neuro-pattern terms), so a "neuronal" framing of hypermethylated genes needs the tested universe. |
| R4-8 | note | Figure 03a deduplicates genes by name, keeping the lowest q (20,991 → 20,969 rows, 10,789 → 10,775 calls). This is negligible but biased toward significance. |

## Proposed corrections and replacement text

1. Replace the Result 4 headline with a statement that gives denominators and a pool-level model, for example:

   > "Under a model allowing variation between DNA pools (edgeR QL, sex and batch; 4 v 4 pools), 5mC differed at 41.6% of 20,109 autosomal gene bodies, 19.5% of 31,668 CpG shores and 18.9% of 28,246 shelves, against 4.6% of promoters, 1.9% of 8,724 measurable CpG islands and 0.7% of TSS regions. Most shore and shelf changes lie within gene bodies changing in the same direction. At matched sequencing information, shores and shelves were called as often as or more often than gene bodies."

   Also report 5hmC: 52.0%, 9.2%, 15.0%, 1.3%, 0.6% and 0.1%.
2. Add a coverage statement for islands and TSS regions (§3), or drop them from the comparison.
3. Replace the sex bullet:

   > "Sex differences in 5mC and 5hmC were confined to the X chromosome, as expected from X inactivation. On autosomes, sex explained no more variation than null interaction contrasts (all 35 balanced relabelings), consistent with the Methods statement."

   Build the PCA panel on autosomes, or show the chrX panel separately.
4. Report chrX separately and exclude chrY (or restrict it to the pseudoautosomal region) in all context counts. Deduplicate the shore and shelf rows.
5. Flag or exclude the chr8 30–43 Mb block in genotype counts.
6. Section 08: pass `universe =` the tested genes to `enrichGO`/`enrichKEGG`. Report the tested-universe term count (732 BP for the autosomal lab hyper set) and the top terms (RNA splicing, vesicle and Golgi transport, autophagy, synaptic vesicle cycle).

## Proposed register entries (for primary Opus)

- **H-R4a (closing audit).**
  - Question: are Result 4's context counts a property of the contexts?
  - Prediction before inspection: if counts reflect information, matched-information call rates would not favour gene bodies.
  - Result: they do not. Gene bodies are called *less* often than shores and shelves at matched information. Shore calls equal the information-plus-baseline expectation (O/E 1.00 lab, 0.91 pool); shelves exceed it (1.36, 1.70).
  - Conclusion: the ordering is mostly feature number × information, plus overlap. Exploratory, post hoc, single cohort.
- **H-R4b.**
  - Question: are there autosomal sex differences?
  - Test: 35-split exact relabeling; pool-level S against null pseudo-factors.
  - Result: none detectable genome-wide. chrX accounts for the PCA sex axis. A few dozen autosomal islands remain model-dependent.
  - Limitation: n = 2 pools per sex × genotype.
- **H-R4c.** evoC coverage at CpG islands is low. 16.4% of CpGs in tested islands are used and 43.9% of islands are untested. Result: measured, not explained.

## Limitations

- All tests use the same eight pools, four per genotype, each a pool of three mice. Pools, not mice, are the experimental unit. With two pools per sex × genotype cell, the sex test can detect only large autosomal effects. For gene-body 5mC the pool SE is about 0.7 pp, so the minimum detectable sex difference is roughly 3–4 pp at α = .001. Smaller autosomal sex differences cannot be excluded.
- The pool-level models assume additive sex and batch effects, as the lab model does. Exact relabeling cannot attain p below 1/35 for any single split.
- The information model is descriptive. It conditions on observed coverage and on the control methylation level, which differs by context for biological reasons (islands near 0%). Its observed/expected ratios are post hoc and are not a test of context biology.
- I used the newer count export. It differs slightly from the release behind the archived BEDs: 99th-percentile difference ≤0.07 pp, 62 gene site-count mismatches. Lab binomial results are quoted from the archived BEDs.
- Context definitions are the lab's GENCODE vM25 annotation files as used by modality. Astra's endpoint corrections (`reviews/final/coordinates/`) were not applied. Shores and shelves are fixed 2 kb flanks of islands.
- The cause of low coverage at islands (GC bias of the evoC library, mappability or another factor) was not investigated.
- `results/pool_models.tsv.gz` (32 MB) stores 6 significant digits. Every call and sign is identical to the full-precision R output, kept at `work/scratch/opus_audit/meth_result4/pool_models_fullprecision.tsv.gz` ([log](logs/models.log), [rerun](logs/analysis_rerun.log), [cross-check rerun](logs/crosscheck_rerun.log)).
- The advisor could not be consulted (rate limit). No second reviewer has checked these numbers.

## Reproduce

```bash
source /data2/codex/research/code/activate.sh
cd /data2/codex/research/reviews/opus_audit/meth_result4
$PY code/counts.py                            # ~4 min; needs work/retained/quant/adult, work/retained/cg, repos/quant_CG_adult
$MARINER/bin/Rscript --vanilla code/models.R  # ~9 min; edgeR 4.4.0, limma 3.62.1, R 4.4.2
$PY code/analysis.py                          # ~2 min
$PY code/sex_details.py
$PY code/untested.py
$PY code/crosscheck.py
$MARINER/bin/Rscript --vanilla code/cgi_sex.R
$MARINER/bin/Rscript --vanilla code/go_check.R  # ~20 min; clusterProfiler 4.14.6, org.Mm.eg.db 3.20.0; seed 20261219
$MARINER/bin/Rscript --vanilla code/go_full.R
$PY code/figure.py
```

Python 3.12 with numpy 2.3.5, pandas 2.3.3, scipy 1.18.1, statsmodels 0.15.0 and pysam 0.24.1. Each log starts with a UTC timestamp and the command.
