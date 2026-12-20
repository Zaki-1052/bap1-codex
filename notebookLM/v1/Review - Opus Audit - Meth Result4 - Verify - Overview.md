# Review - Opus Audit - Meth Result4 - Verify - Overview

Source file: research/reviews/opus_audit/meth_result4/verify/README.md
# Verification of unit meth_result4 (Methylation Result 4: DMR contexts and sex)

This is an adversarial verification by an Opus 5.5 delegate of primary Opus, written December 19, 2026, 20:28–20:55 UTC. It covers the auditor's report in [../README.md](../README.md).

- Writes went only to this folder and `work/scratch/opus_audit/meth_result4_verify/`.
- Lab data, repositories and the auditor's files were read only. No messages were sent.
- **The advisor tool was rate-limited, so no second opinion was obtained on this verification.**

## Bottom line

The auditor's numbers reproduce almost everywhere. I rebuilt them from different inputs:

- the archived DMR BEDs;
- modality's own regional-fraction extracts, rather than the auditor's count rebuild;
- a fresh Tabix rebuild of the per-CpG adult count export.

Two of the auditor's interpretations need qualification:

1. **R4-4 (sex), partly confirmed.**
   - Confirmed: the PCA sex axis is chrX, reproduced exactly.
   - Misleading: "sex ranks 18–34 of 35 balanced relabelings on autosomes".
     - 16 of the 35 balanced splits contain half the genotype contrast. They always occupy ranks 2–17.
     - Rank 18 is therefore the *best* possible rank for any split without genotype.
     - Among the 18 splits orthogonal to genotype, sex ranks 1–17 (median 7.5). It ranks 1st for CpG-island 5mC.
   - Pool-level sex tests also find a small autosomal excess beyond CpG islands. TSS 5mC gives 0–13 sex calls (at least 3 in 7 of 8 fits) against 0–3 for null contrasts. Gene 5mC gives 1–4 calls against 0, with 45–52 sex p < .001 against 20–34 for null contrasts.
   - The replacement text "sex explained no more variation than null interaction contrasts" is too strong. Autosomal sex effects are small, not shown to be absent.
2. **R4-1 (contexts), partly confirmed.** Every count and overlap number reproduces. Three interpretive claims overreach:
   - **"Shores and shelves largely re-count gene-body changes."** 70.1% of tested shores and 62.3% of shelves lie in genes regardless of calls. Intergenic shores are still called at 23.7%.
   - **"At matched information gene bodies are called less often."**
     - This holds for 5mC only where information truly overlaps: deciles 1–8, about 2,825 of 20,109 genes.
     - It reverses in decile 9, where under the pool model 26.8% of 5,112 genes are called against 20.5% of shores and 19.0% of shelves.
     - It fails for 5hmC against shores.
   - **"Counts mostly reflect feature number and information."** Information alone does not explain the short-feature differences. An information-only model gives observed/expected 1.23 for shores, 0.51 for islands and 0.27 for TSS regions. The fit closes only after adding control methylation, which is itself a property of each context.

R4-2, R4-3, R4-5, R4-6 and R4-9 are confirmed. The notes R4-7 and R4-8 also reproduce.

## Inputs (read only)

- **DMR BEDs:** `repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.*.annotation/DMR_*/DMR_{mc,hmc}_control__mutant_*.bed`. These are the six directories named in `_shared_config.R`; for CpG islands that is `DMR_20260402_191006`.
- **Extracts:** `Extract_{mc,hmc}_regional-frac_*.tsv.gz` in each annotation folder. These are the section 85 input for genes. The command was `modality get regional-frac --min-coverage 10`, giving 3-decimal fractions.
- **Annotation BEDs:** `modality/mm10/gencode.vM25.mouse.*.annotation.bed.gz`.
- **Sample metadata:** `modality/metadata.tsv`.
- **Per-CpG adult counts:** `repos/quant_CG_adult/*.genome.modc_quant.tsv.gz`, read with Tabix. The `Start` column is the 1-based position of the C; I checked this against the FASTA (`chr1:3000827` → `CG`).
- **Reference:** `work/reference_data/mm10.fa` (BSgenome mm10 export).

## What I ran

| Script | Purpose | Log | Output |
|---|---|---|---|
| [code/v1_bed_checks.py](code/v1_bed_checks.py) | Counts per context (archived q; BH redone on autosomes), three-context shares, duplicate rows, untested features, overlap of shore/shelf calls with genes and their base rates, information deciles (lab calls), logistic observed/expected, chrY rows | [logs/v1_bed_checks.log](logs/v1_bed_checks.log) | `results/v1_*.tsv` |
| [code/v2_pca_relabel.py](code/v2_pca_relabel.py) | Python reimplementation of the section 85 PCA (all chromosomes, autosomes, chrX); 35-split relabeling on extract fractions | [logs/v2_pca_relabel.log](logs/v2_pca_relabel.log) | `results/v2_pca.tsv`, `results/v2_relabel35.tsv` |
| [code/v3_orthogonal.py](code/v3_orthogonal.py) | Seven orthogonal 2³ contrasts. Rank of S among {S, G×S, G×B, B×S, G×B×S} and among the 18 genotype-orthogonal splits | [logs/v3_orthogonal.log](logs/v3_orthogonal.log) | `results/v3_orthogonal.tsv` |
| [code/v4b_limma_extract_filtered.R](code/v4b_limma_extract_filtered.R) | limma on arcsine fractions from the **lab extracts**: genotype calls in all six contexts and sex calibration | [logs/v4b_limma_extract_filtered.log](logs/v4b_limma_extract_filtered.log) | `results/v4b_*.tsv` |
| [code/v5_island_tss_counts.py](code/v5_island_tss_counts.py) | Tabix rebuild of every autosomal island and TSS region: reference CpGs, CpGs passing the depth rule, tested status, per-pool counts | [logs/v5_island_tss_counts.log](logs/v5_island_tss_counts.log) | `results/v5_island_tss_testability.tsv`; per-feature counts in scratch |
| [code/v8e_island_tss_models_fixed.R](code/v8e_island_tss_models_fixed.R) | limma arcsine and edgeR QL on the rebuilt island/TSS counts; sex calibration | [logs/v8e_island_tss_models_fixed.log](logs/v8e_island_tss_models_fixed.log) | `results/v8e_*.tsv` |
| [code/v7_matched_info_pool.R](code/v7_matched_info_pool.R) | Call rates within information deciles for genes, shores and shelves (5mC), lab and pool-level (extract limma) | [logs/v7_matched_info_pool.log](logs/v7_matched_info_pool.log) | `results/v7_matched_info_pool.tsv` |
| [code/v6_go.R](code/v6_go.R) | GO BP: section 08 definition; autosomal hyper genes with and without a tested universe; one information-matched random set (seed 7) | [logs/v6_go.log](logs/v6_go.log) | `results/v6_go_*.tsv` |
| [code/v9_cre_block.py](code/v9_cre_block.py) | R4-7 with lab calls | [logs/v9_cre_block.log](logs/v9_cre_block.log) | `results/v9_cre_block_lab.tsv` |

Environment: Python 3.12 (`work/environments/astra`), R 4.4.2 with limma 3.62.1, edgeR 4.4.0, clusterProfiler and org.Mm.eg.db (`work/environments/mariner_env`). At most 3 threads.

**My own failed or superseded attempts, kept for the record:**

- `v4_limma_extract.R` and `v8_island_tss_models.R` gave 0 genotype calls in islands and TSS regions, and spurious pseudo-factor calls. They included rows with zero residual variance (0.000 in all pools), which collapses limma's empirical-Bayes prior. v4b and v8b exclude those rows from the fit and keep them in BH with p = 1, which is the auditor's approach.
- `v8b` still gave 0 edgeR calls. `v8c_edger_debug.R` and the cross-application `v8d_edger_on_auditor_counts.R` traced this to a bug in **my** design.
  - The design omitted the Me-indicator (overall level) column, which forces mean logit(Me/Un) to 0.
  - The auditor's code on my counts gives 163 calls; my buggy code on the auditor's counts gives 0. The counts are not the cause.
  - v8e fixes the design.

## Verdicts

### R4-1 (major): context ordering reflects feature number, information and overlap. **Partly confirmed.**

Reproduced exactly from the archived BEDs ([v1 log](logs/v1_bed_checks.log)):

- **Lab 5mC calls, all chromosomes, archived q:** 10,789 / 9,842 / 6,924 / 1,692 / 442 / 192. Name-deduplicated genes: 10,775 of 20,969.
- **Autosomes, BH redone:** 10,568 / 9,753 / 6,875 / 1,681 / 423 / 187.
- **Three-context share:** 5mC 27,555/29,881 (92.2%); 5hmC 20,837/21,470 (97.1%).
- **Shore/shelf 5mC calls overlapping a tested gene:** 77.0% / 80.3%.
- **Same calls inside a same-direction called gene:** 62.7% / 71.1%. The 5hmC values, 61.9% and 72.5%, also match.
- **Top information decile:** 12,172 of 20,109 genes, against 24 features of all other contexts.
- **Decile call rates:** the auditor's "decile 5" and "decile 7" are 0-based labels; they are my deciles 6 and 8. The lab rates 21.4/30.0/25.3% (345 / 4,723 / ~4,848 features) are identical.
- **Information + baseline observed/expected (lab):** genes 0.99, shores 1.00, shelves 1.36, promoters 0.55, islands 1.03 (auditor 1.01), TSS 0.43 (auditor 0.42).

Qualifications:

1. **The overlap is mostly genomic layout.**
   - 70.1% of all tested shores and 62.3% of shelves overlap a gene, so 77.0% and 80.3% of calls doing so is a modest enrichment.
   - Shore 5mC call rates are 40.9% inside called genes (n = 15,736), 16.6% inside only uncalled genes (6,469) and 23.7% outside genes (9,463). Shelves: 39.3%, 10.7% and 12.7% ([v1_overlap.tsv](results/v1_overlap.tsv)).
   - This shows real regional concordance. It does not show that shores are "not separate sites of change", since a quarter of intergenic shores are called.
   - Recommended wording: "the contexts are not disjoint, so their counts cannot be added".
2. **The "matched information" claim is limited to 5mC and to the shared range** ([v7_matched_info_pool.tsv](results/v7_matched_info_pool.tsv), and the auditor's own `stratified_by_information.tsv`).
   - In deciles 2–8 (1-based), genes are called less often than shores and shelves under both models.
   - In decile 9 (5,112 genes), the pool model gives genes 26.8% against shores 20.5% and shelves 19.0%. The lab model gives genes 38.6% against shelves 32.4%.
   - Information is not matched inside decile 9: median log10 calls are 3.99 for genes against 3.73 for shores.
   - For 5hmC, genes exceed shores at matched information in most deciles (pool: decile 6, 15.7% vs 8.3%).
3. **Information alone does not reproduce the context pattern** ([v1_obs_exp_lab_mc_infoonly.tsv](results/v1_obs_exp_lab_mc_infoonly.tsv)).
   - A model with information only gives observed/expected shores 1.23, shelves 1.09, promoters 0.60, islands 0.51, TSS 0.27, genes 0.97.
   - The auditor's near-1.0 values for shores and islands come from adding control methylation, which is a context property (islands near 0%).
   - Supported conclusion: gene bodies lead because of information. Among short features, call rates differ beyond information and are largely aligned with baseline methylation.

**Corrected effect.** The numbers and the "not additive across contexts" point stand. Replace "shores and shelves largely re-count gene-body changes" and "gene bodies are called less often at matched information" with the qualified statements above.

### R4-2 (major): binomial fractions overstate per-context rates. **Confirmed.**

Pool-level limma (arcsine) on modality's **own regional-fraction extracts** ([v4b log](logs/v4b_limma_extract_filtered.log)) is an input independent of the auditor's count rebuild. Called fractions, verifier (auditor in parentheses):

| Mark | Gene bodies | Shores | Shelves | Promoters | CpG islands | TSS |
|---|---|---|---|---|---|---|
| 5mC | 41.54 (41.6) | 18.34 (18.0) | 17.94 (17.7) | 3.91 (3.9) | 2.27 (2.3) | 0.58 (0.6) |
| 5hmC | 51.47 (51.6) | 8.68 (8.5) | 13.35 (13.1) | 1.00 (1.0) | 1.64 (1.6) | 0.19 (0.2) |

- **edgeR QL on my Tabix counts** ([v8e log](logs/v8e_island_tss_models_fixed.log)): islands 5mC 163 (auditor 164), 5hmC 52 (52); TSS 5mC 98 (95), 5hmC 19 (19).
- **Figure 03a percentages:** 51.4, 30.2, 23.8, 8.3, 5.0 and 1.4% recompute from the BEDs.
- **5mC ordering:** genes > shores ≳ shelves > promoters > islands > TSS under every model.
- **5hmC ordering:** shelves exceed shores under every model, so "gene bodies > shores > shelves" holds for 5mC only. This does not affect the paper's claim, which concerns the share of calls, not their order.
- **Caveat:** "overstate" assumes the pool-level model is the right reference. I did not re-test binomial calibration under pseudo-groupings; that rests on Astra's `investigations/assay_model/`.

### R4-3 (major): CpG islands and TSS regions are mostly unmeasured. **Confirmed.**

From the Tabix rebuild ([v5_island_tss_testability.tsv](results/v5_island_tss_testability.tsv)):

- **Untested features:** 6,815 of 15,539 autosomal islands (43.9%) are untested. So are 7,000 of 20,581 unique TSS regions (34.0%); the auditor's 7,002/20,593 counts 12 duplicate annotation rows.
- **Test rule:** every tested feature has at least one CpG with mean depth ≥10. Fifteen islands and 12 TSS regions have a passing CpG in the newer export but were untested; this is a release difference or ties at exactly 10.
- **Reference CpGs:** tested islands contain 602,208 reference CpGs, matching exactly. The BED uses 98,834 (16.4%); my rebuild passes 99,160 (16.5%), with a median of 8 of 53 per island.
- **Depth of untested islands:** median 4.6 per pool (auditor 4.8; definitions differ slightly).
- **Methylation of measured island CpGs:** median control 5mC 0.0%. Only 4,830 of 8,724 tested islands have any 5mC call in any pool.

### R4-4 (major): the sex difference is a chrX effect. **Partly confirmed.**

Confirmed exactly by an independent Python reimplementation of section 85 ([v2_pca.tsv](results/v2_pca.tsv)):

| PCA | Result |
|---|---|
| 5mC, all chromosomes | PC1 42.64%, PC2 11.82%; PC2 r with sex −0.92 |
| 5hmC, all chromosomes | PC1 48.80%, PC2 11.10%; PC2 r with sex −0.95 |
| chrX share of PC2 squared loadings | 18.6% (5mC), 23.6% (5hmC), from 4.1% of features |
| 5mC, autosomes | PC2 r with sex 0.01 |
| chrX only | PC1 r with sex −0.99 |

Not confirmed as stated:

1. **The relabeling rank is misleading** ([v3_orthogonal.tsv](results/v3_orthogonal.tsv)).
   - 16 of the 35 balanced splits put 3 mutants with 1 control, so they carry half the genotype contrast and always rank 2–17.
   - "Sex ranks 18–34" therefore means sex fell somewhere within the 18 genotype-free splits.
   - Within those 18, sex ranks 5, 13, 3, 11, 4, 17, 14, 16, **1**, 7, 8 and 5 across the 12 autosomal context × mark sets. It ranks 1st for island 5mC.
   - Against the four interaction contrasts alone, sex has the largest rms in 4 of 12 sets: gene 5mC (1.262 vs 1.211–1.252 pp), shore 5mC, island 5mC (2.00 vs 1.84–1.91) and TSS 5hmC.
   - By the share of features with |Δ| ≥ 5 pp, sex is rank 1 or 2 for 5mC in all six contexts.
   - This is not significant (these sets share pools), but it is not "no more than null".
2. **Pool-level sex calls exceed the null in islands and TSS regions, not islands alone** ([v4b](results/v4b_limma_extract_sex.tsv), [v8e](results/v8e_island_tss_sex.tsv)):
   - island 5mC: S 42–46 against X 4–13;
   - TSS 5mC: S 0–13 (at least 3 in 7 of 8 fits; p < .001 counts 17–39 against 10–29) against X 0–3. The auditor's own table gives 5–9 against 0–2 but omits this from the text;
   - gene 5mC: S 1–4 against X 0, and 45–52 sex p < .001 against 20–34 null.
3. **Autosomal PCs are not free of sex.** The autosomal 5mC PC3 has r = −0.63 with sex, and the autosomal 5hmC PC2 has r = −0.51. With n = 8 these are compatible with chance.

**Corrected effect.** The PCA "sex difference" is the X chromosome; that headline stands. On autosomes sex effects are small. They form no leading PC and are near pool-noise level in gene bodies, shores and shelves. A modest excess appears in 5mC at a few dozen CpG islands and up to about a dozen TSS regions. Suggested replacement for the auditor's text:

> "Sex differences in 5mC and 5hmC were concentrated on chrX (X inactivation and dosage). On autosomes, sex effects were small: they formed no leading principal component, and pool-level tests found sex differences at about 42–46 CpG islands, up to 13 TSS regions and 1–4 gene bodies (FDR 5%), against 0–13 for null interaction contrasts. With two pools per sex × genotype cell, autosomal sex differences below about 3–4 pp cannot be excluded."

### R4-5 (minor): chrX and chrY are included without separate reporting. **Confirmed, with two small corrections.**

- **chrX 5mC calls under archived q:** genes 252, shores 124, shelves 84, promoters 21, islands 18, TSS 6. All are included in the BH families.
- **chrY calls in Figure 03a:** 2 shelves (identical duplicate rows) and 1 island for 5mC; 2 islands for 5hmC. All match.
- **Correction 1, the PAR boundary.** One of the two called chrY islands, chrY:90,741,077–90,744,975, ends about 0.9 kb proximal of the mm10 PAR start (90,745,845). It carries the 5mC call (q = .026) and one 5hmC call (q = .0037).
  - Female pools cover it at mean depth 16.6–19.6, against 12.9–13.2 in males, so it behaves as X-shared sequence.
  - "All lie in the PAR" is therefore imprecise but substantively right.
- **Correction 2, Kdm5d.** "Covered in females" is a trace: 26–27 calls per female pool against about 4,000–4,500 per male pool.
- **BH families.** Redoing BH on autosomes changes the gene fraction by 0.15 points (10,537 against 10,568 of 20,109). The auditor's example, 51.4 vs 52.6, also mixes in name deduplication and chrX rows; the "<1 point" conclusion stands.

### R4-6 (minor; in the README but not in the JSON): duplicate shore and shelf rows. **Confirmed.**

- DMR BEDs: 993 and 464 extra rows with identical coordinates. Annotation BEDs, all chromosomes: 1,307 and 537.
- Extra autosomal lab 5mC calls in duplicate rows: 144 and 74. The auditor reports 72 for shelves; the difference is trivial.

### R4-9 (minor): section 08 GO uses no universe. **Confirmed** ([v6_go_summary.tsv](results/v6_go_summary.tsv), [v6_go_top15.tsv](results/v6_go_top15.tsv)).

| Gene set and background | Verifier | Auditor |
|---|---:|---:|
| Autosomal hyper genes (7,118 mapped), default background | 2,749 BP terms | 2,749 |
| Same genes, tested universe (18,048) | 731 | 732 |
| Information-matched random tested set, tested universe | 0 | 0–6 |
| Same random set, default background | 3,490 | 3,334–3,498 |
| Section 08 exact definition, all chromosomes | 2,742 | archived table 2,709 (probably an org.Mm.eg.db version difference) |

- All 15 top terms remain in the tested-universe result, and none appears in the matched random set.
- 51 of 731 tested-universe terms match the neuronal pattern.

### Notes

- **R4-7, Cre block.** Reproduced with lab calls: genes 79.2% of 53 vs 52.5%; shores 54.7% of 86 vs 30.7%; shelves 46.5% of 86 vs 24.3%; promoters 23.5% of 51 vs 8.5% ([v9](results/v9_cre_block_lab.tsv)).
- **R4-8, name deduplication.** 20,991 → 20,969 rows and 10,789 → 10,775 calls; both reproduce.

## Limitations

- **Extract inputs.** The pool-level checks for genes, shores, shelves and promoters use modality's 3-decimal regional fractions with `--min-coverage 10`. They are not the auditor's exact counts. Rounding adds about 0.05 pp of noise per pool. Islands and TSS regions were rebuilt from Tabix counts.
- **edgeR beyond islands and TSS.** I did not independently re-run edgeR for genes, shores, shelves or promoters. The auditor reports 0 disagreements with Astra's independent gene run.
- **Site-count rule.** My rebuild passes slightly more CpGs than the BEDs: 96.6% of islands and 98.8% of TSS regions match exactly, and the rest mostly differ by 1. The causes are ties at a mean depth of exactly 10 and release differences in 4 of 8 libraries. Conclusions are unaffected.
- **Relabeling statistics.** The 12 context × mark sets share the same eight pools and overlapping features. They are not independent replicates, and no formal test of the small autosomal sex excess is possible with 4 df.
- **No second opinion.** The advisor was unavailable (rate limit).

## Proposed register entry (for primary Opus)

- **H-R4b, revised.**
  - Autosomal sex effects are small, not absent.
  - The 35-split rank statistic in the original audit is dominated by genotype-leaking splits. Use S against the four interaction contrasts instead.
  - Island and TSS 5mC show a modest excess of sex calls over null contrasts.
  - The PCA sex axis is chrX; that conclusion is unchanged.
