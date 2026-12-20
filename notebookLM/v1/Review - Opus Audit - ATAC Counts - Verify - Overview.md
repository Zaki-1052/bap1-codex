# Review - Opus Audit - ATAC Counts - Verify - Overview

# Verification of unit `atac_counts`

Adversarial verifier for primary Opus. Started 21:03 UTC, December 19, 2026; last updated 21:58 UTC. Read-only on lab files. My code is in [code/](code/), logs with UTC timestamps are in [logs/](logs/) and tables are in [results/](results/). Scratch work is in `/data2/codex/work/scratch/opus_audit/atac_counts_verify/`.

I tried to refute each critical, major or minor finding in [../README.md](../README.md) with my own checks. The main differences from the auditor's route:

- **Counts.** I recounted with Subread featureCounts 2.0.1 and pysam on the lab's 251126 BAMs. The auditor used parquet fragments.
- **Statistics.** I used edgeR quasi-likelihood. DESeq2 appears only where I needed DiffBind's own call totals.
- **Region sets.** I rebuilt them with bedtools.
- **DiffBind normalization.** I read it from the installed DiffBind 3.16 namespace (`pv.normfacsLIB`, `pv.DESeq2ContrastResults`).

## Verdicts

| Finding | Auditor severity | Verdict | One line |
|---|---|---|---|
| AC1: text and plots come from two DiffBind runs | major | **confirmed** | All counts and the BED/matrix identities reproduce exactly. Two refinements below. |
| AC2: the gain excess depends on scale | major | **confirmed, with refinements** | The independent edgeR recount reproduces the up shares. No consistent large-effect asymmetry survives a correct re-centring. |
| AC5: mates counted as reads | minor | **confirmed; effect corrected** | The mechanism is confirmed independently. Real read counting adds 6–8% of calls under every library-size definition tested. Exact doubling, the auditor's proxy, adds 10% on my counts. |
| AC4: consensus differs from Methods; Epi control uses 5 files | minor | **confirmed, with corrections** | The Epi rebuild is exact: 5 files reproduce it, while 6 files match only 5,635 regions. **The full-peak consensus rule is recovered**: per genotype at least 2 of 5 peak files, merged, union. The auditor called it unrecovered. 250731 ctrl6 and mut6 peaks are excluded. The Ctr2 peak file is on EC2 at another path. |
| AC6: S6D promoter wording | minor | **confirmed** (numbers exact) | Better classed as a wording note: the sentence reads naturally as up vs down, which holds. |
| AC7: "6%" should be 5% | minor | **confirmed** | 4,159 / 75,867 = 5.48%. No coherent denominator gives 6%. |

AC3 and AC8 are notes and outside the refutation remit. I did not re-test them.

## AC1. Two DiffBind runs

[code/v1_tables.py](code/v1_tables.py) · [log](logs/v1_tables.log) · [summit widths](logs/v1b_summit_widths.log) · [BED widths](logs/v10_small.log)

**Full-peak table** (`mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt`; md5 3387b113… matches `emseq-repo/data/diffbind/ATAC_diffbind.txt`):
- 75,867 rows. 13,422 at FDR < 0.05; the count is the same at FDR ≤ 0.05.
- 9,263 up (12.210% of rows), 4,159 down (5.482%).
- Autosomes only: 13,161 calls, 9,075 up and 4,086 down.

**Annotated full-peak workbook:** 75,658 rows, 13,421 calls, 9,262 up and 4,159 down.

**Summit workbook** (`cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx`):
- 80,061 rows, 11,364 calls, 7,620 up (9.518%) and 3,744 down (4.676%).
- The Signif, Up and Down sheets hold 11,364, 7,620 and 3,744 rows.

**Plots.** I opened the `fin_forfigures/ATAC_adult_Bap1_all` volcano and MA PNGs. Both titles read "11364 FDR<=0.050" and "11364 FDR < 0.050".

**BEDs and matrices.**
- `genomewide_plots/ATAC_up.bed` and `ATAC_down.bed` (7,620 and 3,744 rows) equal the summit run's up and down windows exactly, as written (start and end).
- All four `heatmap_outputs/matrix_bullardaddis_*h2ak119ub_atac_{up,down}.gz` matrices have the same row sets: 7,620 and 3,744 rows, with `group_boundaries` [0, 7620] and [0, 3744].
- Against the full-peak table's summit windows, 2,151 of 7,620 up and 1,388 of 3,744 down windows are identical. This reproduces the auditor's numbers.

**Refinements.**
- **Not all summit windows are 401 bp.** 726 of 80,061 (0.9%) are wider, up to 1,336 bp, and 85 of them are significant. DiffBind merges overlapping recentred windows. In the 4K/4L BEDs, 55 up and 30 down windows are wider than 400 bp. The auditor's "80,061 401-bp windows" should read "summit-centred windows, 99.1% of them 401 bp".
- **The legends state no counts.** The S6B legend reads "within peak regions identified by MACS2 narrow", and the 4K/4L legends name no run. The text–figure inconsistency is therefore conditional on which artwork was submitted, as the auditor says. The identities themselves are certain.
- **No plots of the full-peak run exist in the searched trees** ([log](logs/v11_plot_search.log)). I searched `DPA/`, `hic/cool/paper/`, `mariner_hi-c/peaks/`, `diffbind_rep/` and `genomewide_plots/` for ATAC volcano and MA plots. `paper/reference/diffbind/fullpeak_diffbind/` holds workbooks only.
  - The genome-wide ATAC plots found are `fin_forfigures` (11,364, the summit run) and two older runs under `DPA/original/`.
  - The other ATAC plots belong to analyses restricted to other peak sets: `in_K27ac`, `in_K27me3` and `enhancer`.
  - So I found no plot titled 13,422 that could have supplied S6B/C. This makes it more likely, though still not certain, that the submitted S6B/C show the summit run.

## AC2. The direction balance depends on scale

[code/v3_featurecounts.sh](code/v3_featurecounts.sh) · [log](logs/v3_featurecounts.log) · [code/v6_de.R](code/v6_de.R) · [log](logs/v6_de.log) · [results/v6_de_summary.tsv](results/v6_de_summary.tsv) · [results/v6_heldout_dates.tsv](results/v6_heldout_dates.tsv) · [results/v6_library_offsets.tsv](results/v6_library_offsets.tsv) · [scale-free shape check](code/v4_shape.py), [log](logs/v4_shape.log)

**Setup.**
- featureCounts on the 75,867 full-peak regions: fragments with `-p`, MAPQ ≥ 15, primary alignments, duplicates kept.
- edgeR QL tests on 74,435 autosomal regions, with library size = mapped reads from `samtools idxstats`.

**Share of FDR < 0.05 calls that gain accessibility** (auditor's values in brackets):

| Scale | `~genotype` | `~date + genotype` |
|---|---|---|
| Library size | 0.679, from 10,391 calls (auditor 0.665) | 0.684 (auditor 0.667–0.693) |
| TMM on peak counts | 0.481 (auditor 0.478) | 0.476 |
| RLE on peak counts | 0.465 (auditor 0.459) | 0.458 (auditor 0.453) |

**Genotype offset between libraries.** I took each library's median log2(count / library size) minus the peak mean, over 37,273 peaks with mean CPM > 1 ([code/v14_tail_chrM.py](code/v14_tail_chrM.py), [log](logs/v14_tail_chrM.log)).
- Mutant minus control, pooled: +0.156 (SE 0.147, Welch 95% CI −0.178 to +0.490, 6 v 6).
- Date 250310: +0.284 (CI −0.61 to +1.18). Date 250731: +0.028 (CI −0.33 to +0.39). The auditor reported +0.27 and +0.06.
- The library-size excess therefore rests on an offset that is not established across libraries. Its interval spans zero, but it is not shown to be absent. It is carried by ctrl1 and ctrl3 at 250310.

**Within one collection date (3 v 3), edgeR:**
- 250310: library-size up share 0.774 (2,048 calls); TMM 0.430 (12,057 calls).
- 250731: library-size 0.572 (auditor's DESeq2: 0.495); TMM 0.454.

**Held-out replication across dates.** Calls made at one date, with the sign of the logFC read at the other date:
- Library-size scale: 89.96–99.31% keep their sign.
- TMM scale: 93.90–96.99% keep their sign.
- Reference (fraction of non-significant peaks with a positive logFC): about 53% on TMM in both directions.
  - On the library-size scale, peaks selected at 250731 and scored at 250310 have a reference of **77%** positive. The auditor did not report this. Up-call agreement in that direction (98.6%) is therefore less informative on that scale.
  - The TMM result is clean, and it confirms that individual changes replicate.

**Refinement 1: no consistent large-effect asymmetry.** I tested whether large changes stay gain-biased after the global offset is removed.
- **edgeR TMM, |logFC| > 1, pooled.** 2,579 up and 2,239 down (53.5% up). Among significant calls with |logFC| > 1: 2,368 and 2,052 (53.6%). RLE gives 52.3%.
- **By date.** The same TMM large-effect up share is 0.485 at 250310 and 0.613 at 250731, so the pooled bias is not consistent.
- **The lab's own Fold column.** DiffBind shrinks this column (`pv.DESeq2ContrastResults`, `shrink=TRUE`, apeglm or ashr by contrast type); FDR comes from the unshrunk Wald test.
  - Re-centred at its shrunk median (+0.086): |x| > 1 gives 60.9% up. That under-corrects, because shrinkage pulls the median toward zero.
  - Re-centred at the composition offset of the unshrunk scales (+0.16 to +0.18): |x| > 1 gives 50.9–48.4% up (1,430/1,379 to 1,360/1,448). |x| > 0.5 gives 48.3–45.7%.
  - Only the extreme tail, |x| > 1.5, stays gain-biased: 58.8–60.9%, about 760 regions ([log](logs/v14_tail_chrM.log)). This uses the lab table as it stands, which still includes chrX and the 53 Cre-window calls; it is not cleaned of genotype-linked loci.
- **Conclusion.** "About 0.85:1 under composition scales" holds for significant calls. Large effects are roughly balanced, and the pooled bias is weak and inconsistent between dates. "Not a stable biological property" stands. The auditor's claim needs no softening here.

**Refinement 2: chrM does not drive the genotype offset.**
- **FRiP.** The offset correlates with FRiP (fragments in peaks over mapped pairs) at Spearman 0.97 across the 12 libraries. This is close to tautological, because a median count over library size is a FRiP-like quantity.
- **chrM share.** Across the 12 libraries, Spearman with the offset is −0.04 ([results/v10_frip_offsets.tsv](results/v10_frip_offsets.tsv)). Within a date it is +0.20 at 250310 and −0.66 at 250731 (n = 6 each).
- **chrM in the denominator.** Mutant minus control mean log2(1 − chrM share) is −0.003 pooled, −0.022 at 250310 and +0.017 at 250731. Counting chrM reads in the library size therefore barely moves mutants relative to controls.
- **Correction to the auditor.** The statement that the offsets "follow the chrM share" should be dropped for the genotype offset.
- **Date assignment.** The chrM shares independently support the date assignment that the per-date results rest on. Libraries 1–3 have at most 3.1% chrM and libraries 4–6 at least 7.1%, in both genotypes ([results/v10_frip_offsets.tsv](results/v10_frip_offsets.tsv)).
- The background-bin TMM variant (72%) was not re-checked.

## AC5. Mates counted as reads

[code/v2_reads_vs_fragments.py](code/v2_reads_vs_fragments.py) · [log](logs/v2_reads_vs_fragments.log) · [code/v7_fit_sizefactors.py](code/v7_fit_sizefactors.py) · [log](logs/v7_fit_sizefactors.log) · [code/v8_de_fitted.R](code/v8_de_fitted.R) · [log](logs/v8_de_fitted.log)

**The mechanism is confirmed by two independent routes.**

1. **pysam, sample of regions.** I counted 750 autosomal regions, 150 per width bin. DiffBind's DESeq2 library normalization is size factor = lib / mean(lib), read from `pv.normfacsLIB`. I rebuilt Conc as log2 mean normalized count.
   - Lab Conc minus my read-based Conc: median +0.010 (+0.004 to +0.070 by width bin). Lab minus fragment-based Conc: +1.028.
   - The same holds per genotype: controls 0.010 vs 1.028; mutants 0.008 vs 1.030.
   - Reads per fragment are 1.94, 1.98, 2.00, 2.02 and 2.04 from the narrowest to the widest bin. "Exactly 2× fragments" should therefore read "approximately 2×, i.e. counts of overlapping reads".
2. **Fit of the overall count scale.** I fitted the 12 size factors to the lab Conc_ctrl and Conc_mut columns over 69,783 peaks. The mean fitted factor is 0.966 with read counts and 0.509 with fragment counts. DiffBind's factors average 1 by construction.

**The impact is smaller than reported.** I ran DESeq2 as DiffBind runs it (local fit, Wald, BH, unshrunk p) on my featureCounts read and fragment matrices, under four library-size definitions ([code/v13_de_asrun.R](code/v13_de_asrun.R), [log](logs/v13_de_asrun.log), [results/v13_de_asrun.tsv](results/v13_de_asrun.tsv)).

Calls on all 75,867 regions. The lab table has 13,422.

| Library sizes | Reads (each mate) | Fragments | Read excess | Lab calls recovered with the same sign, by reads; lab-only; new |
|---|---|---|---|---|
| idxstats, all mapped reads | 12,024 | 11,355 | +5.9% | 11,927; 1,495; 97 |
| All MAPQ≥15 reads | 13,251 | 12,422 | +6.7% | 12,945; 477; 306 |
| Proper-pair MAPQ≥15 reads | 14,098 | 13,104 | +7.6% | 13,162; 260; 936 |
| Auditor's inferred "as run" | 13,727 | 12,677 | +8.3% | 13,050; 372; 677 |

- On the 74,435 autosomal regions the excess is the same: +5.9% to +8.3%. With the as-run sizes, reads give 13,478 calls and fragments 12,443, against the lab's 13,161.
- **Which reconstruction matches the lab.** The closest match to the lab total and call set is real read counting with all MAPQ≥15 reads as library sizes: 13,251 calls, with 783 calls differing from the lab set.
- **Why the auditor gets more.** The auditor's +11.1% (13,083 against 11,778) used exactly doubled fragment counts. I tested that proxy on my own matrices ([code/v17_doubled.R](code/v17_doubled.R), [log](logs/v17_doubled.log)), with the as-run sizes on autosomal regions:

  | Counts | Calls | Change from fragments |
  |---|---|---|
  | Fragments | 12,443 | — |
  | Fragments × 2 | 13,685 | +10.0% |
  | Real reads | 13,478 | +8.3% |

  - Reads per fragment are 1.91–1.97 per library, not 2.
  - So exact doubling overstates the read-counting effect by about 2 points. That accounts for most of the gap between my 8% and the auditor's 11%.
  - The auditor's fragment baseline (11,778) also differs from my featureCounts `-p` count at the same library sizes (12,443). This is probably the fragment definition (proper pairs from parquet, against featureCounts pairs with either mate overlapping), but I did not establish it.
- The exact lab count is not reproduced by any variant. The BAM differences (mut1 +4.1%; the 250731 inputs absent) and the unknown library-size definition remain.
- **Corrected effect:**
  - Counting reads instead of fragments adds 6–8% of calls under every library-size definition tested.
  - A fragment recount gives about 11,100–12,900 calls depending on library sizes and fragment definition: about 12,400 with the best-matching sizes, and 11,778 in the auditor's version.
  - "Explains most of the gap between the two runs" is plausible but not established, because the runs also differ in their regions (75,867 full peaks against 80,061 windows).
- **Failed attempt, logged.** Fitting all 12 per-library size factors to the lab's group Conc columns identifies the overall scale. It does not identify the split between libraries of the same genotype. Fitted relative factors depart by up to ±0.21 log2 from every library-size definition, and DESeq2 with them gives 17,712 calls. I did not use them for any conclusion.

## AC4. Consensus construction

[code/v5_epi_ctrl.sh](code/v5_epi_ctrl.sh) · [log](logs/v5_epi_ctrl.log) · [code/v9_epi_ctrl_six.sh](code/v9_epi_ctrl_six.sh) · [log](logs/v9_epi_ctrl_six.log)

**Full-peak table widths.** 17,675 of 75,867 regions are under 150 bp, and the minimum is 2 bp. The `width` column equals end − start + 1 throughout.

**Five-file rebuild.** I used `bedtools multiinter` on the 5 available control subtracted narrowPeak files, kept bases covered by at least 2 files, merged them, and kept regions of at least 200 bp.
- The rebuild has 37,382 regions; the auditor's had 37,320.
- It contains all 37,179 regions of `Epi/ATAC_ctrl.bed` exactly. The lab file's minimum width is 200.

**Six-file rebuild.**
- First I checked the lab's subtraction method on Ctr1. Partial `bedtools subtract` of `250123blacklist.bed` from the MACS2 peaks.xls reproduces the lab file row for row (69,228 of 69,228).
- I rebuilt 250310 Ctr2 (N702_N503) the same way from `/data/rs_256/atac_workdir/macs2.narrow.all.frag.aug18/…Ctr2…_peaks.xls`: 88,152 peaks, 87,621 after subtraction. This matches the auditor.
- The six-file consensus (at least 2 files, at least 200 bp) has 43,810 regions, of which only 5,635 are identical to the lab file. This matches the auditor.
- **Correction: the Ctr2 subtracted file is on EC2** ([log](logs/v12_ctr2_found.log)). The auditor says it is absent on EC2. It is missing only at the path that `ATAC_instance.csv` names. A copy sits at `/data2/rs_256/hic/cool/mariner_hi-c/peaks/atac_seq/raw/250310_ATAC_N702_N503_…_peaks.narrowPeak_subtracted.bed`, 87,621 rows, identical to my rebuild.
  - Its Ctr1 neighbour in that folder is byte-identical (md5) to the `Func_annotation_v2` copy.
  - That folder holds 10 of the 12 files: it lacks 250731 Ctr3 and Mut3.
  - The conclusion stands: `Epi/ATAC_ctrl.bed` was built without this file, and a copy exists on EC2 now. I cannot tell whether it existed when the Epi consensus was made.

**The full-peak consensus rule is recovered** ([code/v19_consensus_match.py](code/v19_consensus_match.py), [log](logs/v19_consensus_match.log), [code/v20_consensus_rule.sh](code/v20_consensus_rule.sh), [log](logs/v20_consensus_rule.log)). This contradicts the auditor's "exact rule unrecovered".
- **The lab script.** `mariner_hi-c/peaks/atac_seq/generate_consensus.sh` sits beside `raw/`. It does the following:
  - assigns 250310 replicates 1–3 and 250731 replicates 1–2 only (`Ctr[12]_3…`, `[mM]ut[12]_3…`; its comment reads "Batch 2 (250731): 2 control + 2 mutant replicates");
  - keeps chr1–19, X and Y;
  - per genotype, runs `bedtools multiinter`, keeps coverage ≥ 2, then `merge`;
  - writes `consensus_all_combined.bed` as the union of the control and mutant consensus.
- **The match.** All 75,867 DiffBind table regions equal rows of `consensus_all_combined.bed` (78,674 rows), with table `Peak_Start` = BED start, so DiffBind read the 0-based BED start as 1-based. No other `consensus_*.bed` comes close.
- **Independent rebuild.** My bedtools rebuild from the 10 files in `raw/` reproduces `consensus_all_combined.bed` exactly: 78,674 of 78,674, with 69,192 control and 70,300 mutant regions.
- **Dropped regions.** 2,807 consensus regions are not in the table. 251 are on chrY, none overlap the lab blacklist, and their widths run 1–3,978 bp (median 228). Why DiffBind dropped them is not established; it may be a count filter.
- **Consequences:**
  - The Methods' "≥2 replicates within a condition" is what was run.
  - The ≥150 bp filter was not applied.
  - Only 5 of the 6 peak files per genotype were used: the 250731 ctrl6 and mut6 peak files are excluded. Their BAMs are still counted.
  - The auditor's "Ctr2 peaks were present when the consensus was made" is right.
  - The auditor's statement that the Methods rule "is not what was run" is half right: the replicate rule matches and the width filter does not.

**Earlier search** ([code/v16_peaklist_search.sh](code/v16_peaklist_search.sh), [log](logs/v16_peaklist_search.log)). I first searched for a text file of exactly 75,860–75,870 lines and found none. It failed because DiffBind drops regions, so the input list is longer (78,674 rows). The listing of `mariner_hi-c/peaks/` ([log](logs/v18_peaks_parent.log)) found the list.

## AC6. S6D annotation

[code/v1_tables.py](code/v1_tables.py) · [log](logs/v1_tables.log). Lab ChIPseeker column from the annotated full-peak workbook.

Promoter share:

| Group | Promoter regions | Share |
|---|---|---|
| Up | 2,232 / 9,262 | 24.10% |
| Down | 415 / 4,159 | 9.98% |
| Not significant | 17,993 / 62,237 | 28.91% |

- Up vs not significant: OR 0.781, p = 2.6 × 10⁻²². Up vs down: OR 2.86.
- Intron plus distal, down vs not significant: 78.43% vs 61.42%, OR 2.29.
- Not reported by the auditor: up regions are also enriched in intron plus distal relative to unchanged regions (65.87% vs 61.42%, OR 1.21, p = 1.2 × 10⁻¹⁶).

The manuscript sentence reads naturally as a comparison between up and down regions, and that comparison holds. I would class this as a wording note rather than an error. The auditor's suggested wording is accurate.

## AC7. "6%"

4,159 / 75,867 = 5.482%. Other denominators:
- annotated workbook: 5.497%;
- autosomal down over autosomal rows: 4,086 / 74,435 = 5.489%.

The only way to reach 6% is double rounding, 5.48 → 5.5 → 6. Confirmed.

## Limitations

- **BAMs.** All recounts use the lab's 251126 realignments, not the DiffBind input BAMs. Those are absent at the sample-sheet path; I did not search for them elsewhere. The auditor reports that mut1 has 4.1% more fragments than the lab's MACS2 input. The date and library numbering (ctrl/mut 1–3 = 250310) follows `ATAC_instance.csv` and the auditor's MACS2 fragment-total identity check, which I did not repeat.
- **Library sizes.** The DiffBind library sizes as run are unknown.
  - The AC2 edgeR fits use idxstats mapped reads.
  - The AC5 DESeq2 runs (v13, v17) test four definitions, including the auditor's inferred as-run sizes.
  - Call totals on the library-size scale depend on this choice. The read-versus-fragment increment does not change much: 6–8%.
- **Not re-checked.** I did not re-check AC3 (vector, Cre and regional clusters), AC8 (processing details), the background-bin TMM scale, the summit-run recount, or the `snp_blocks` items.
- **Resources.** Each job used at most three threads, but some overlapped:
  - featureCounts (`-T 3`, 21:11–21:20 UTC) overlapped the v4 shape check and the v5 bedtools rebuild;
  - v13 (DESeq2, 21:37–21:44) overlapped v14–v16;
  - v17 overlapped v18–v20.

  Briefly, about 4–5 cores were busy.

## Proposed changes to the auditor's report

1. **AC1:** describe the summit run as "summit-centred windows, 99.1% of them 401 bp (726 merged windows up to 1,336 bp)". The 4K/4L BEDs include 55 up and 30 down merged windows.
2. **AC2:**
   - Keep the finding and the major severity.
   - Add that the pooled library-size offset is +0.16, with a 95% CI of −0.18 to +0.49 across 6 v 6 libraries. It is not established.
   - Add that, after removing the composition offset, large effects are roughly balanced: |log2FC| > 1 gives 48–54% gains. Only |log2FC| > 1.5 (about 760 regions) stays about 60% gains. The pooled tail bias is inconsistent between dates (49% and 61%).
   - Drop the claim that offsets follow the chrM share: Spearman −0.04 across libraries; the mutant-minus-control log2(1 − chrM) is −0.003.
   - Report the 77% library-scale reference for 250731 → 250310.
3. **AC5:**
   - Replace "exactly 2× fragment counts" with "counts of overlapping reads (≈1.94–2.04× fragments by region width)".
   - Replace "about 11% more calls" with "about 6–8% more calls than fragment counting under every library-size definition tested". Exact doubling gives +10.0% on my counts (v17), which accounts for most of the 11%.
   - The best-matching reconstruction is reads with all-MAPQ≥15 library sizes: 13,251 calls against 13,422; 12,945 lab calls recovered with the same sign. Its fragment counterpart has 12,422 calls.
   - Soften "explains most of the gap between the runs" to "may explain part of the gap".
4. **AC4/AC8:**
   - The 250310 Ctr2 subtracted peak file is on EC2 at `mariner_hi-c/peaks/atac_seq/raw/`. Replace "absent on EC2" with "absent at the sample-sheet path".
   - Replace "exact rule unrecovered" with the recovered rule: `mariner_hi-c/peaks/atac_seq/generate_consensus.sh`, per genotype at least 2 of 5 peak files, merged, union of genotypes, no width filter. It gives `consensus_all_combined.bed` (78,674 rows), and DiffBind kept 75,867 of them.
   - Add for Methods: the 250731 ctrl6 and mut6 peak files were excluded from the consensus, though their BAMs were counted.
5. **AC6:** downgrade to a note.

**Proposed `hypotheses.md` entry for Opus to integrate.** Verification of `atac_counts`, December 19, 21:50 UTC.
- AC1, AC4 and AC7 are confirmed exactly. No plot of the full-peak run was found.
- The full-peak consensus rule is recovered: `generate_consensus.sh`, at least 2 of 5 peak files per genotype, union, no width filter. It excludes the ctrl6 and mut6 peak files.
- AC2 is confirmed with an independent engine and independent counts. Large effects are balanced after re-centring.
- AC5's mechanism is confirmed (offset +0.01 with reads, +1.03 with fragments). Its impact is 6–8% for real read counting; exact doubling gives 10% on the same counts.
- AC6's numbers are exact; it is reclassified as a wording note.
- The Ctr2 peak file is present on EC2 at another path.
