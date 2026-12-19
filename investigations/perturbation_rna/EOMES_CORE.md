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
