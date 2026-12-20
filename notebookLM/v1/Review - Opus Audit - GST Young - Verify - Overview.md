# Review - Opus Audit - GST Young - Verify - Overview

Source file: research/reviews/opus_audit/gst_young/verify/README.md
# Verification of audit unit gst_young (MeCP2-GST "no change in young neurons")

Adversarial verifier for primary Opus. Work 20:49–21:22 UTC, December 19, 2026. I wrote only in this folder and in `work/scratch/opus_audit/gst_young_verify/`.

## Verdicts

| Finding | Auditor severity | Verdict | What changes |
|---|---|---|---|
| GY1: young null holds only as a bound | minor | **partly confirmed** | The library-size bound reproduces to four decimals from independent counts and survives MAPQ ≥ 30 with deduplication. It is the directly measured bound: about 8–13% of the adult effect, depending on the adult reference run. The "13% after background correction" is wrong. The lab's Bowtie2 reference is hard-masked (1.35 of 2.46 Gb readable; already recorded by Astra), and the auditor divided by the full autosomal length. Corrected, the background-adjusted bound is roughly 16–29%; it depends on the model and is illustrative only. |
| GY2: 0 vs 8,248 calls is not like-for-like | minor | **confirmed, with a wording caveat** | The 984 figure reproduces (974 with DiffBind library sizes, 943 with my own), and so does the interaction (4,599 lib, 4,338 TMM). The proposed fix calls 4,516 an "age-by-genotype interaction" without saying it is equally a run-by-genotype contrast. Better support comes from the same-run aggregate contrast: +1.96 log2 on the lib scale and +1.17 on the peak-relative scale, both excluding zero. |
| GY3: run term raises adult calls by 23% | major | **confirmed, replacement number corrected** | The increase reproduces on the lab's own DiffBind counts with the lab's fitType "local": 10,177 calls (7,748 up, 2,429 down), +23.4% over the exactly reproduced 8,248 (10,087 autosomal). The auditor's replacement of 10,041 is autosomal and on its own counts, so it is not like-for-like with 8,248. By the >20% rule the severity stays major. The parametric fit gives +17% (sensitivity only). |

## Inputs and independence

- **Independent counts.** featureCounts 2.1.1 (`cleave` env) was run directly on all 30 lab GST BAMs over the lab's adult DiffBind regions, read from the archived lab table. Settings: read pairs, both ends aligned, non-chimeric, MAPQ ≥ 15, duplicates kept, `-O`. Whole-chromosome features give the library totals. [code](code/run_featurecounts.sh) · [log](logs/featurecounts.log)
- A second pass covered the lab's P13 401 bp windows (24 BAMs). [code](code/run_featurecounts_p13win.sh)
- **Lab ground truth.** I recovered the lab's own DiffBind raw counts for the adult 7 v 7 from `260806_..._normalized_counts.csv`. Normalized × size factor is integral to within 10⁻¹¹ in all 14 libraries. [code](code/lab_counts.py) · [size factors](results/lab_adult_sizefactors.tsv)
  - The recovered size factors equal the auditor's `diffbind_libsize` ratios to within 4 × 10⁻¹⁵ ([check](results/libsize_vs_lab_sizefactors.tsv)).
- **Counter validation.** My featureCounts columns match the lab's DiffBind counts in all 14 adult libraries: sum ratio 1.0004–1.0005, 96.7–99.5% of regions identical ([table](results/fc_vs_lab_counts.tsv)). My autosomal MAPQ ≥ 15 totals equal the auditor's `aut_frag_q15` exactly in 29 of 30 libraries ([table](results/fc_totals_vs_auditor.tsv)).
- **Labels** were parsed from BAM file names, not from the auditor's library table.
- **Software:** R 4.4.2, DESeq2 1.46.0 and edgeR 4.4.0 (lab `R_env`, unmodified); Python 3.12 (`work/environments/astra`).

## GY1. P13 effect at adult-up sites

The auditor's sites are the 6,418 lab adult-up calls (autosomal, FDR < 0.05, Fold > 0). The lib-scale effect is the mean mutant minus mean control log2 share of autosomal MAPQ ≥ 15 fragments ([code](code/fc_matrix.py), [table](results/fc_effects.tsv)).

| Run | Auditor | Verifier (featureCounts) |
|---|---|---|
| P13, 5 v 5 | −0.0004 (−0.155, +0.154); relabel p 1.0 | **−0.00042 (−0.1549, +0.1541); relabel p 1.0 (252 splits)** |
| Adult 250917, 5 v 5 | +1.601 (1.104, 2.099) | **+1.6014 (1.1041, 2.0986)** |
| Adult 260404, 1 v 1 (held out) | +2.023 | **+2.0227** |
| Adult 250724, 2 v 2 | +1.539 | +1.555 (see note N1) |
| P12, 2 v 2 | +0.065 (−0.307, +0.438) | +0.0654 (−0.3070, +0.4379) |
| P13, rel scale | +0.048 (−0.112, +0.207) | +0.0475 (−0.1124, +0.2074) |

**Refutation attempts that failed to move the null:**
- *Duplicates and MAPQ.* On the auditor's unanalysed MAPQ ≥ 30 deduplicated matrices, the P13 effect is −0.0013 (−0.152, +0.149). P13 5 v 5 DESeq2 makes 0 calls (min padj 0.62), while adult 250917 makes 8,215. These use the auditor's counts. [code](code/dedup_check.R) · [effects](results/dedup_effects.tsv) · [calls](results/dedup_calls.tsv)
- *Dispersion where power matters.* edgeR common dispersion over all adult regions is 0.0586 for P13 and 0.0583 for adult 250917, matching the auditor's 0.0585 and 0.0582. At the adult-up sites alone it is 0.0625 for P13 and 0.0808 for adult, so P13 is no noisier where the adult effect lives. After `filterByExpr` these are different row sets: 4,669 sites for P13 and 6,402 for adult. [log](logs/fc_deseq.log)
- *Calls.* P13 5 v 5 makes 0 calls on the adult regions (min padj 0.240) and 0 on its own windows (min padj 0.366 with DiffBind library sizes, 0.364 with mine) ([adult regions](results/fc_deseq_calls.tsv), [P13 windows](results/p13win_calls.tsv)).
- *Undeleted mutants.* This uses a different convention from the auditor: samtools indexed counts of read-1 alignments (proper pairs, MAPQ ≥ 30) over the floxed exon 6–12 core against the 2 × 10 kb flanks. All 7 young mutants show deletion: retention 0.11–0.25, against 0.82–1.18 in young controls ([table](results/bap1_retention_verify.tsv), [code](code/bap1_core.sh)). This confirms GY6.

**The bound is a range, not one number.** The P13 upper 95% bound on the lib scale (0.154) is:
- 9.6% of adult 250917 (+1.60, in the selection);
- 7.6% of held-out 260404 (+2.02);
- 13% of 250724 held out from 250917-selected sites (+1.17, auditor's value).

On the peak-relative scale it is 13.8%.

**Error in the background-corrected bound.** The auditor computed genome-average background as autosomal fragments ÷ 2,462,745,373 bp, the full `.fai` length. The Bowtie2 index named in every BAM's `@PG` line (`/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10`) is hard-masked:
- its FASTA has only 1,348,436,804 non-N autosomal bases;
- of 319,559 and 227,429 sampled read-1 alignments (P13 control 1 and adult 250917 control 1), none fall on a mostly-N reference span ([code](code/masked_ref_check.py), [log](logs/masked_ref_check.log));
- 7.9% of the lab-up region bases are N.

Counting both the genome and the regions in readable bases ([code](code/bound_check.py), [table](results/bound_check.tsv)):

| Background definition | P13 control enrichment at adult-up sites | P13 specific-signal upper bound | Ratio to adult (250917 / 260404 / 250724) |
|---|---|---|---|
| Auditor: total autosomal length | 2.46× | +0.25 log2 | 0.13 / 0.11 / 0.15 |
| Non-N genome and regions | 1.46× | +0.44 log2 | **0.19 / 0.17 / 0.23** |
| Outside all adult regions, non-N | 1.53× | +0.41 log2 | **0.18 / 0.16 / 0.23** |
| Non-N, capture width + mean fragment length | 1.32× | +0.55 log2 | **0.23 / 0.21 / 0.29** |
| Outside regions, + fragment length | 1.38× | +0.50 log2 | **0.22 / 0.19 / 0.27** |

The fragment-length rows count capture width correctly: any-overlap counting captures fragments starting up to one fragment length before a region. Mean fragment length is 139–195 bp per library ([table](results/fragment_lengths.tsv), [code](code/frag_len.py)), about 10% of the mean adult-up region width (1,640 bp).

So the background-corrected statement should read "roughly 15–30%, model-dependent", not "≤ 13%". The formula (E·2^r − 1)/(E − 1) becomes steep as E approaches 1, so the background-adjusted figure is illustrative. **The directly measured bound is the lib-scale one, ≤ about 8–13%.**

It also follows that the young libraries carry only weak signal at the adult-up sites, about 1.3–1.5× background rather than 2.5×. Every enrichment in the auditor's `enrichment.tsv` is overstated by a factor that depends on the site set's N fraction; it is about 1.68 at the lab-up sites. Ratios between runs are unaffected.

The masked reference is not new. Astra recorded it in [polycomb/reference_check.md](../../../../investigations/polycomb/reference_check.md) and [masking/results/sequence.tsv](../../../../investigations/masking/results/sequence.tsv): 1,047,471,934 extra autosomal N. What is new here is its consequence for this unit's enrichment and bound arithmetic.

## GY2. Like-for-like comparison and the direct interaction

- **Region geometry.** The archived tables confirm 401 bp windows for the young runs (median width 401; 93,156 P13 and 164,974 P12 windows) against adult full peaks (median 1,547 bp, 36,804 regions) ([table](results/archived_runs.tsv)).
- **Adult on P13 windows.** On the P13 windows, the adult 7 v 7 (lab design) makes 974 calls (737 up, 237 down) with DiffBind library sizes and 943 with mine, against the auditor's 984 ([code](code/p13win_deseq.R), [table](results/p13win_calls.tsv)). That is about 8.4× fewer than on full peaks (8,175 autosomal), not the "about tenfold" in the README. P13 makes 0 on the same windows. I did not check the 1,929 figure on the P12 windows.
- **Interaction** (adult 250917 genotype effect minus P13 genotype effect; [code](code/fc_deseq.R), [table](results/fc_deseq_calls.tsv)):

| Implementation | Auditor | Verifier |
|---|---|---|
| 30-library edgeR QL, `~0+grp+grp:geno`, library size | 4,516 (4,300 / 216) | 4,599 (4,400 / 199) |
| Same, TMM | 4,341 | 4,338 (3,847 / 491) |
| 20-library edgeR QL, `~age*cond`, library size / TMM | — | 4,395 / 4,025 |
| 20-library DESeq2 Wald on the interaction | — | 4,702 (4,456 adult > P13) |
| Same-run a260404 − P12, 30-library edgeR, library size / TMM | 1,745 / 242 | 2,101 / 240 |

The same-run count moves by 20% with the library-size definition: the auditor used DiffBind sizes, I used featureCounts totals. This confirms the auditor's point that it is fragile.

**Caveat the proposed fix omits.** P13 (run 260226) and adult 250917 are different sequencing runs and different animals. The 4,516 sites are therefore a run-by-genotype difference as much as an age-by-genotype one. Two pieces of evidence are better that run does not explain it:
1. **Aggregate, same run (260404), at the adult-up sites** ([code](code/samerun_aggregate.py), [table](results/samerun_aggregate.tsv)). A 1 v 1 has no replicate variance of its own, so the intervals borrow the adult 250917 SD (0.31) for the adult side and the P13 SD (0.10) for the P12 side.
   - **Lib scale:** adult 260404 +2.02 against P12 +0.065, a difference of +1.96 (approximate 95% interval 0.92 to 2.99).
   - **Library-wide offset:** about 0.8 of that difference is a shift that also appears at unchanged adult peaks (lib-scale genotype effect +0.56 in the 260404 pair, −0.23 in P12).
   - **Peak-relative scale:** the same contrast is +1.17 (0.13 to 2.21). The P12 rel term (+0.29) is itself biased upward (GY5), so this estimate is conservative.
   - The sign survives on both scales.
2. **Pattern across runs.** The adult effect replicates in three runs (+1.55, +1.60, +2.02), and the young effect is near zero in two (−0.0004, +0.065).

## GY3. Run term in the adult 7 v 7

All results below are on the lab's own DiffBind counts ([code](code/lab_counts_deseq.R), [table](results/lab_counts_run_term.tsv)).

| Model | Calls (up / down) | Autosomal | Lab calls retained |
|---|---|---|---|
| `~cond`, fitType local (lab design) | **8,248 (6,483 / 1,765)**, identical to the archive | 8,175 | 8,248 / 8,248 |
| `~run + cond`, fitType local | **10,177 (7,748 / 2,429)** | 10,087 | 8,242 (99.9%), all same sign |
| `~cond`, fitType parametric | 8,248 | 8,175 | — |
| `~run + cond`, fitType parametric | 9,635 (7,518 / 2,117) | 9,550 | 8,232 |

On my featureCounts matrix with my own library sizes, the condition-only model gives 8,013 and the run model 10,112 (+26%). The auditor's edgeR gives +30% (library size) and +22% (TMM).

The increase is therefore real. With the lab's settings (DiffBind uses fitType "local") it is +23.4%. Across normalizations and fits the range is +17% (parametric, a sensitivity result only) to +30%. The design is balanced (2 v 2 and 5 v 5), so the run term only removes residual variance and does not change the direction of any effect.

**Corrected replacement:** "With a sequencing-run term (250724 vs 250917), 10,177 regions at FDR < 0.05 (7,748 up, 2,429 down), compared with 8,248; 99.9% of the original calls are retained with the same sign." On autosomes the figure is 10,087 against 8,175.

The auditor's 10,041 is autosomal-only and comes from its own counts, in which one library is low (N1). By the stated >20% rule the severity stays **major**. My own judgement is that the interpretation is unchanged and the count depends on the threshold and fit.

## Notes found while verifying

- **N1. The auditor's counts for `adult_gst_mut_250724_1` (S48mut1, index_42) are 5.9% below DiffBind's.**
  - Cause: this BAM alone was never filtered to proper pairs. Its `@PG` chain lacks the `samtools view -f 3 -F 4 -F 8` step that the other 29 BAMs carry, as a grep of all 30 headers shows ([table](results/pg_proper_pair_filter.tsv), [log](logs/pg_check.log)). The auditor's HDF5 store keeps proper pairs only: 1,255,535 against 1,333,627 region fragments, 56.5% of regions identical ([table](results/lab_vs_auditor_counts.tsv)).
  - The auditor's DESeq2 still uses DiffBind's library size of 7,146,834.5 for it, which includes the dropped reads.
  - Consequence: in the auditor's fits this mutant sits about 0.09 log2 low. That explains part of 8,195 against 8,175, and the 250724 lib effect of 1.539 against my 1.555.
  - featureCounts (both ends mapped, no proper-pair requirement) matches DiffBind for this library (ratio 1.0005).
- **N2. Hard-masked reference.** Astra already recorded this (see GY1). It affects any enrichment-over-genome or per-bp density computed against `.fai` lengths in this unit, including `enrichment.tsv` and the enrichment numbers cited in GY5 and GY8 (for example "20.7×", "3.4× against 4.0×"). Ratios between libraries are unaffected.
- **N3. Not checked:** GY4 (pooled-young decreases), GY5 P12 details beyond the 45 calls (reproduced: 45, all down), the GY8 held-out down-site numbers, PCA, and the 2 v 2 and 5 v 5 subsampling power runs.

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/gst_young/verify
PY=/data2/codex/work/environments/astra/bin/python; R=/home/ubuntu/miniconda3/envs/R_env
$PY code/build_saf.py                      # regions from the lab table + archived call counts
bash code/run_featurecounts.sh             # 30 BAMs, adult regions + whole chromosomes (~8 min, 3 threads)
bash code/run_featurecounts_p13win.sh      # 24 BAMs, P13 windows (~5 min)
$PY code/lab_counts.py                     # lab's own DiffBind counts from its normalized counts
conda run --prefix $R Rscript code/lab_counts_deseq.R
$PY code/fc_matrix.py; $PY code/fc_vs_lab.py
conda run --prefix $R Rscript code/fc_deseq.R
conda run --prefix $R Rscript code/p13win_deseq.R
conda run --prefix $R Rscript code/dedup_check.R
bash code/bap1_core.sh > results/bap1_core_counts.tsv
$PY code/masked_ref_check.py; $PY code/frag_len.py; $PY code/bound_check.py; $PY code/samerun_aggregate.py
```

Every log in `logs/` starts with `START <UTC> cmd:` and ends with `EXIT <code> <UTC>`. The first `lab_counts.py` run failed an integrality assertion because three libraries have no region with a raw count of 1. The script now tries k/min for k = 1–4; that run is logged.
