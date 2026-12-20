# Review - Opus Audit - Upstream - Overview

Source file: research/reviews/opus_audit/upstream/README.md
# Upstream inputs reused by Opus O1–O5: audit

Delegate unit `upstream` of the Opus closing audit. Written 2026-12-19, about 16:15–19:45 UTC, with a pause in the middle. Every check here was made after the O1–O5 outcomes had been seen. These are defect and sensitivity checks, not prospective tests.

## Bottom line

- **One defect reproduced in Opus code.** `research/code/opus/bam_fragments.py` keeps half of every library (item 2). The effect on reported numbers is ≤0.012 log2 at class level and ≤0.008 on the O2 P12 effects. It adds a systematic +0.03 to the O2 control developmental change. A full-pair refit shows that RING1B duplicate collapsing does not create the RING1B domain depletion.
- **The upstream inputs are what Opus says they are.** This covers fragment rules, identities, genotype and date pairing, the DiffBind thresholds and the PC1 orientation (items 1, 2, 4, 5).
- **Two provenance facts are new and worth recording.**
  - The H2AK119ub control "consensus" is the union of peak calls from only two of the six control libraries.
  - The lab consensus peak sets were cut out of the Math1-Cre regions. Opus's classes then call that territory "quiet" (items 3 and 6).
- Neither fact changes a reported number by more than 0.02 log2.

## Question

Are the inputs O1–O5 reused correct, identical in processing across the libraries compared by genotype, and correctly mapped from run to library, genotype and date? The six items are as assigned. A finding counts only when it is reproduced and its effect on a reported number is quantified.

## Inputs (absolute paths)

| Input | Path |
|---|---|
| Adult public-read fragments (Astra) | `/data2/codex/work/retained/fragments/SRR*.parquet`; receipts in `/data2/codex/research/investigations/fragments/results/SRR*_{complete,trim}.json` |
| Public metadata | `/data2/codex/research/investigations/fragments/results/public_metadata.tsv` |
| Opus lab-BAM fragments | `/data2/codex/work/retained/opus/fragments/*.parquet`, made by `/data2/codex/research/code/opus/bam_fragments.py` from the BAMs in `jobs.txt` and `jobs2.txt` in the same folder |
| Full-pair references from the same lab BAMs | P12 H3K27ac: `/data2/codex/work/retained/fragments/original/`; P12 H2AK119ub: `/data2/codex/work/scratch/opus/other_assays/fragments/`; P12 H3K27me3 and RING1B: `/data2/codex/work/retained/polycomb/bam_fragments/` |
| Adult H3K27me3 fragments | `/data2/codex/work/retained/opus/fragments_me3_adult/` |
| Full-mm10 remaps (3 H2AK119ub pairs) | `/data2/codex/work/retained/masking/fragments/` |
| O1 50 bp labels | `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz` |
| Control consensus peaks | `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`; per-library calls one level up |
| DiffBind overlays | `/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed`; workbook `/data2/rs_256/hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_H2AK119ub_annotated.xlsx`; export `/data2/codex/repos/mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt`; lab scripts and sheets `/data2/rs_256/workdir/DPA/` |
| PC1 table | `/data2/codex/work/retained/contacts/pc1_bins.parquet`, built by `/data2/codex/research/investigations/contacts/code/development.py` from `/data2/rs_256/hic/Homer_ref/{P13,adult}_compartments.txt` |
| Cre regions and blacklists | `/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed`, `/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed`, `/data2/codex/repos/mariner_hi-c/tads/mm10-blacklist.v2.bed` |

## Item 1. Astra's adult public-read fragment parquets

**Code path.** The libraries are realigned by `investigations/fragments/align.py`, called for H2AK119ub through the masking machinery described in `investigations/masking/ubiquitin.md`:

1. Original archive FASTQ, or NCBI normalized SRA, with size and MD5 checked.
2. fastp 1.0.1: PE adapter detection, poly-G trimming, length ≥20, no deduplication.
3. Bowtie 2.5.4 `--dovetail --phred33 --seed 1` on the lab hard-masked index `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10`. The default `-X 500` applies, the same as the lab's own Bowtie 2.4.2 runs.
4. `pairs.cpp`:
   - keeps primary proper pairs only, with both mates on the same autosome;
   - takes the fragment as the outer aligned endpoints and checks it against TLEN;
   - assigns MAPQ as the minimum of the two mates;
   - accepts spans from 1 to 65,535.

The parquet keeps duplicates. O1 `composition.py` applies MAPQ ≥30, then drops duplicate `(ch, left, span)` regardless of read-1 orientation, then assigns each fragment by its midpoint.

**Same processing across the genotypes compared.** All 12 adult H2AK119ub libraries went through the same tools, versions and index. The one difference is the download route. Three libraries came from the normalized SRA archive: Ctrl1, Mut2 and Mut3. That puts the two routes on opposite genotypes within the 2023-09-27, 2024-01-03 and 2024-07-25 dates.

Mut3 (normalized) and Mut4 (original) share a date and a genotype. Their O1 class shares differ by at most 0.075 log2. Same-route replicate pairs differ by 0.045–0.187 ([route_check.tsv](results/route_check.tsv)). FASTQ q30 rates of the normalized libraries (0.90–0.95) show unbinned qualities. **No route effect is detectable.**

**Identity.**
- All 37 public-read parquets match the sha256 in their receipts, and every receipt label matches the public name ([A table](results/inline_checks_A_public_parquets.tsv)).
- Sex, from the chrY/chrX proper-pair ratio in the receipts, agrees with the metadata for all 12 H2AK119ub libraries: males 0.10–0.17, females 0.046–0.050.
- It also agrees for H3K27me1 and, on a mark-specific scale, H3K4me3.
- For adult H3K27ac this crude ratio is not decisive: LateMut1 at 0.048 sits with the females. Astra's track-fingerprint identity check (`investigations/fragments/results/residual_mapping.tsv`) covers that mark.
- The run → numbered library check for H2AK119ub is Astra's `investigations/masking/results/read_identity.tsv`.
- Genotype comes from `Mut` in the public name and date from `collection_date`. Both are consistent with the receipts.

**Observation (note).** On 2023-09-27, Ctrl1 has a median span of 87 bp and Mut1 132 bp, so the first date contrasts two libraries with different digestion. Opus's sensitivity unit already stratifies by fragment length (`investigations/ub_composition/sensitivity/README.md`).

## Item 2. Opus's lab-BAM parquets (P12 H2AK119ub, H3K27ac and H3K27me3; adult RING1B)

**Defect reproduced.** `bam_fragments.py` runs `samtools view -f 66` (proper pair and read 1, which already selects one record per pair) and then keeps only `$9>0` (TLEN > 0). The docstring calls this "TLEN > 0 to count each pair once". In fact it **drops every pair whose read 1 is the right-hand mate**, which is half the data.

- All 32 parquets retain 49.7–50.2% of the full-pair fragments from the same BAM. Every retained key is present in the full set ([fragment_parity_libraries.tsv](results/fragment_parity_libraries.tsv)).
- Read-1 orientation is random with respect to position, so the loss is close to unbiased. It halves the counts.
- Two further differences from Astra's route:
  - MAPQ is read 1's alone, not the pair minimum.
  - Span is |TLEN|.
- Neither is consequential. The Opus files against the full-pair files restricted to read-1-forward pairs differ by ≤0.002 in every class effect ([log](logs/small_summaries.log)), so the ≤0.012 below comes from losing half the pairs.

**Effect on reported numbers.** Unit-paired class effects (O1 rule, archived labels) differ between the half and full files by at most 0.012 log2 ([fragment_parity_effects.tsv](results/fragment_parity_effects.tsv)):

| Series | me3_only − quiet, half | me3_only − quiet, full |
|---|---:|---:|
| RING1B | −0.508 | −0.497 |
| P12 H3K27me3 | −0.543 | −0.536 |
| P12 H2AK119ub | −0.019 | −0.019 |
| P12 H3K27ac | +0.010 | +0.011 |

Rerunning O2 (`temporal.py` imported unchanged, only the P12 paths swapped; [code](code/temporal_fullpairs.py), [comparison](results/temporal_fullpairs_compare.tsv)):

| O2 quantity | Half-pair files | Full-pair files |
|---|---:|---:|
| Canonical elements, P12 H2AK119ub | +0.457 (46% of adult) | +0.450 (45%) |
| Canonical elements, P12 H3K27ac | −0.426 (33% of adult) | −0.434 (33%) |
| Adult held-out effects | unchanged | unchanged |
| Control developmental change, H2AK119ub | +0.421 | +0.449 |
| Control developmental change, H3K27ac | +1.438 | +1.449 |

- The developmental change shifts by +0.028 to +0.037 for H2AK119ub and +0.010 to +0.028 for H3K27ac in every element group.
- This is a systematic shift. Adult controls use full pairs and P12 controls half pairs, and the 0.5-count offset weighs twice as much on half counts.
- The between-group differences Opus reports are preserved:
  - H2AK119ub: +0.42 vs +0.13 becomes +0.45 vs +0.16.
  - H3K27ac: +1.44 vs +0.82 becomes +1.45 vs +0.84.
- Element-level P12 H2AK119ub effects correlate r = 0.84 between the half and full files. Element-level uses therefore carry extra noise.
- **Severity.** The value at unchanged elements moves from +0.13 to +0.16, about 22% relative, which is near the "major" threshold. I call it minor because the reported contrast between groups is unchanged: canonical minus unchanged is +0.289 with half pairs and +0.288 with full pairs. Primary Opus may prefer to restate the two values.

**Consumers of the half-pair files.**
- Research code:
  - `investigations/ub_composition/code/compartment_axis.py` (O3 RING1B, P12 H2AK119ub, H3K27ac and H3K27me3 series);
  - `investigations/temporal_order/code/temporal.py` (O2 P12), and through its outputs `p12_by_date.py` and `level_strata.py`.
- Audit units: `reviews/opus_audit/settle_ctrl3/` (`bap1_floxed_coverage.py`, `cre_marker.py`), `me3_matching/`, `astra_timing/`.
- Unaffected: `other_assays` used full-pair files from `bam_pairs.py` and the polycomb route.
- Other audit units (`code_main`, `code_delegates_2`, `rederive_offsets_background`, `rederive_me3_compartment`) flag the same defect independently.

**O3 RING1B refit with full pairs, with and without duplicate collapsing** ([code](code/ring1b_dedup.py), [unit effects](results/ring1b_dedup_unit_effects.tsv), [matched](results/ring1b_dedup_matched.tsv)). The question was whether the RING1B libraries' duplicate saturation drives the result. Under the O1 rule, the share of MAPQ≥30 fragments that are unique is low and uneven within pairs ([libraries](results/ring1b_dedup_libraries.tsv)):

| Pair | Control unique share | Mutant unique share |
|---|---:|---:|
| 260810 pair 1 | 0.57 | 0.22 |
| 260810 pair 2 | 0.33 | 0.28 |
| 260810 pair 3 | 0.18 | 0.41 |
| 260430 pair 5 | 0.45 | 0.39 |

| Matched contrast (O3) | Half pairs, archived route | Full pairs, deduplicated | Full pairs, duplicates kept |
|---|---:|---:|---:|
| me3_only − quiet, all | −0.424 | −0.415 | −0.460 |
| me3_only − quiet, A | −0.595 | −0.580 | −0.651 |
| me3_only − quiet, B | −0.176 | −0.173 | −0.186 |
| active − quiet, all | −0.501 | −0.498 | −0.497 |

- The sign is negative in 3 of 4 pairs in every version.
- **Duplicate collapsing does not create the RING1B depletion.** Keeping duplicates makes it slightly larger.
- **New observation.** Across the four pairs, the unmatched me3_only − quiet effect is almost perfectly predicted by the within-pair gap in unique share:
  - r = −1.00 (r = −0.96 for active − quiet).
  - Pair 1, whose mutant is much less complex, gives +0.19. Pair 3, whose control is less complex, gives −1.27.
  - A linear fit puts the effect at zero gap near −0.60.
  - So the mean depletion survives this adjustment, but the variation between pairs tracks library complexity, a proxy for IP enrichment.
  - With four pairs this is descriptive. It quantifies the "weaker mutant IP" alternative Opus already listed for RING1B.

**Identity.** All 32 BAM headers show the same lab index ([B table](results/inline_checks_B_lab_bams.tsv)).
- **Labels.** The genotype in the BAM name, the input FASTQ name and the parquet name agree for all 32, and the replicate number agrees for all 8 P12 H2AK119ub.
- **P12 H2AK119ub naming.** The BAM names keep the original sequencing indices: 7–10 for the 230815 batch, which also name the lab's `230815index7P12ctrl1…` peak files, and 25–28 for the 2024 batch. The FASTQs carry resequencing indices 27–34 (S39–S46), with the same genotype and replicate.
- **Sex.** chrY/chrX calls match the public metadata for all 24 P12 libraries. RING1B pairs are sex-matched: 1/2 male, 3/4 female, 5/6 female, 9/10 male.
- **Pairing.** The RING1B pairs used by `compartment_axis.py` (`(idx+1)//2`), `other_assays` and the lab sheet `Ring1B_instance.csv` agree.

**Adult H3K27me3.** The eight files in `fragments_me3_adult/` are byte-identical to `work/retained/polycomb/fragments/`, and their sha256 matches the polycomb retained-file record ([log](logs/me3_adult_record_check.log)). They come from the same public-FASTQ route on the lab index; producer `investigations/ub_composition/other_assays/code/align_me3.py`.

## Item 3. Control peak sets that define the classes

No generating script exists on EC2. I searched `/data2/rs_256`, `/data/rs_256`, `/media/rs_256`, `/home/ubuntu` and `repos/` for scripts naming the files. The files date to 2026-07-11 20:03, eight minutes after `Func_annotation_v2/chr6_chr8_artifacts.bed` was written.

I reverse-engineered the rule from the blacklist-subtracted per-library calls ([code](code/consensus_provenance.py), [subsets](code/consensus_subsets.py), [summary](results/consensus_provenance_summary.tsv), [subset search](results/consensus_subsets.tsv)):

| Set | Reconstructed rule (control libraries only) | Intervals matched ±1 bp | bp Jaccard |
|---|---|---:|---:|
| K27me3_ctrl | bp covered by ≥2 of 5 SEACR calls: 230927 P56 plus the four public adult controls 240103, 240725, 250401 ×2 | 15,147 / 15,198 | 0.994 |
| K27ac_ctrl | ≥2 of 6 | 19,352 / 19,463 | 0.990 |
| K4me3_ctrl | ≥2 of 4: the four public adult controls | 9,605 / 9,605 | 0.995 |
| ATAC_ctrl | ≥2 of 5 MACS2 calls; then width ≥200 bp and Cre regions removed | all but 1 of 58,711 keep/drop decisions ([log](logs/atac_consensus_gap_followup.log)) | 0.844 before the width rule |
| **K119ub_ctrl** | **union of two calls: 240103 ctrl_1 (public LateCtrl2) and 240725 ctrl-1 (LateCtrl3 or LateCtrl4)** | **33,258 / 33,258** | **0.996** |

- All five sets are control-only: no consensus bp is covered only by mutant calls. All exclude the Math1-Cre regions (item 6).
- The H2AK119ub set is the weakest. 13.4% of its intervals are called in just one of the six controls.
- The adult H3K27me3, H3K4me3, H3K27ac and H2AK119ub sets are therefore defined from libraries that are also among those compared.
  - H3K27me3: Opus already flagged this, and `me3_selection_check.py` gave −0.32 with independent peak sets.
  - H3K27ac: five of the six control libraries are the public adult controls: 240103 ctrl_1, 240812 ctrl-1 and ctrl-2, and 250401 ctrl3 and ctrl4. O2's 19,050 elements are these peaks, so the adult H3K27ac effects in O2 are in-sample with respect to the element universe. O2's group selection uses held-out dates, but the universe does not. The P12 effects are out of sample. I did not quantify this.

**Selection effect for H2AK119ub, quantified** ([code](code/heldout_ub_union.py), [results](results/heldout_ub_union_effects.tsv)). I rebuilt the labels with the same rule and size, a union of two control calls, in-sample versus held-out for each date. The rebuild reproduces the archived labels to the bit ([validation](results/heldout_ub_validation.tsv)).

| Class | In-sample minus held-out, by date | Mean |
|---|---|---:|
| quiet | −0.005 to +0.012 | +0.002 |
| me3_only − quiet | −0.012 to +0.005 | −0.002 |
| ub_other | −0.080 to +0.006 | −0.030 |

- The ub_other row shows the expected regression to the mean. It is largest when the in-sample library contributes the most peaks: 230927, at −0.080.
- For the archived pair, at its own dates (2024-01-03 and 2024-07-25), the effect is −0.001/+0.006 on ub_other and ≤0.005 on quiet.
- A ≥2-of-N variant gives the same picture ([heldout_ub_effects.tsv](results/heldout_ub_effects.tsv)).
- **No reported O1 number moves by more than about 0.01.**

## Item 4. DiffBind adult H2AK119ub full-peak overlays

**Thresholds** ([code](code/diffbind_overlay_check.py), [results](results/diffbind_overlay_check.tsv)). The three BEDs equal the workbook Output classes exactly, with no fold-change cutoff (up Fold min +0.16; down max −0.18). The extra workbook rows are on chrUn and random contigs.

| Overlay | Rule | Rows |
|---|---|---:|
| up | FDR < 0.05 and Fold > 0 | 16,710 |
| down | FDR < 0.05 and Fold < 0 | 5,086 of 5,095 workbook rows |
| invariant | FDR ≥ 0.05 | 19,558 of 19,566 workbook rows |

**Run and counting.**
- The workbook calls equal the lab export `K119ub_diffbind_results_summit_appended_ap.txt`: 40,852 shared rows, 0 different calls (Astra, `paper/evidence/workbooks.tsv`).
- The export's column layout (Summit_* + Peak_* + Conc_mut/Conc_ctrl/Fold/p.value/FDR) is the output of `/data2/rs_256/workdir/DPA/ap_ml_diffbind.R`:
  - DiffBind builds its own consensus from the sheet's peak files (default minOverlap), pooling control and mutant;
  - `dba.count(summits=TRUE)` counts reads on the **full** consensus peaks; summit windows are appended only for annotation;
  - contrast by condition with minMembers 2; `dba.analyze` with the installed version's defaults;
  - `dba.report(th=1)`.
- That script's mtime (2026-08-23) is later than the export (2026-03-24), so **this attribution is probable, not proven**. The DiffBind version is unknown.

**Input libraries: not identified** ([code](code/diffbind_universe.py), [results](results/diffbind_universe.tsv), [supplied-peakset test](results/diffbind_universe_peaksets.tsv), [sheet search](logs/diffbind_sheet_search.log)). The export has 41,371 intervals; no candidate reproduces them.

| Candidate universe | Intervals | Exact (±1 bp) matches | bp Jaccard |
|---|---:|---:|---:|
| 6 v 6 sheet (`K119ubsamples_instance.csv`), union of peaks in ≥2 samples | 41,337 | 872 | 0.82 |
| 4 v 4 "v3" sheet | 33,645 | 2,943 | 0.78 |
| 4 v 4 "v3" sheet with ≥1 sample | 45,315 | 4,011 | 0.77 |
| `K119ub_consensus.bed`, the closest Epi set | 39,521 | 10,689 | 0.79 |

- The lab's "peaksonly" sheets carry no peak files; they go with a user-supplied peakset.
- No adult H2AK119ub `normalized_counts.csv` exists under DPA.
- The interval count favours the 6 v 6 sheet, but the coordinates do not confirm it.
- All 12 BAM paths in the 6 v 6 sheet are absent on EC2 ([log](logs/diffbind_sheet_paths.log)), so the counts cannot be re-derived.

**Coordinates.** The BED coordinates are DiffBind one-based inclusive (Astra, `memory/fullpeaks.md`). `composition.py` reads them as 0-based. The left edge is off by 1 bp, which changes a 50 bp bin only when the start is a multiple of 50. This is negligible.

## Item 5. PC1 table

`pc1_bins.parquet` has 95,394 autosomal 25 kb bins present at both ages.

**Source.** The HOMER tables in `/data2/rs_256/hic/Homer_ref/` are md5-identical to `/data2/rs_256/hic/cool/paper/reference/homer/`. Their columns are `…/ctrl_M{1,2,3}/…25x50kb.PC1` and `mut_M{1,2,3}`, which is three replicate maps per genotype and age. `adult_ctrl` and `P13_ctrl` are exact means of the three control replicates, and `change` equals HOMER's `Difference` to 3 × 10⁻¹⁰ ([log](logs/pc1_audit.log)).

**Orientation** ([orientation](results/pc1_orientation.tsv), [agreement](results/pc1_library_agreement.tsv)). Positive values are the A compartment on every chromosome and in every library; no chromosome or library is flipped.

- **Against control H3K27ac bp:** Spearman rho > 0 in all 304 chromosome × age × series cases (min +0.25).
- **Against TSS count:** rho > 0 in 300 of 304. The four exceptions are chr7 P13 mutant replicates and their mean, at −0.008 to −0.013. Their rho with H3K27ac is +0.26 ([log](logs/pc1_ntss_cases.log)).
- **Between libraries:** inter-library rho ≥ 0.956 within each age, and ≥ 0.824 between P13 and adult controls on every chromosome.

**Caveat.** `compartment_axis.py` reads the table's `clean` column but does not filter on it. Item 6 quantifies the Cre part. The O1 class shares do not depend on PC1.

## Item 6. Readable mask and Cre regions

**Is the mask genotype-dependent?** The mask is a fixed reference property, but how much signal it hides could differ by genotype.

- **Full-mm10 remaps** of three date pairs ([code](code/mask_genotype.py), [pairs](results/mask_genotype_pairs.tsv)). Lab-masked territory holds 33.9–35.0% of unique MAPQ≥30 fragments in controls and 33.7–34.2% in mutants. The log2 mutant/control readable share is +0.006, +0.020 and +0.001, mean +0.009.
- **Consequence.** O1 single-class effects on the lab index sit about 0.009 log2 below their whole-genome equivalents. Class-minus-class contrasts are unaffected.
- **Proper-pair fraction.** It is higher in mutants on 3 of 4 dates, in the same direction.
- **Agreement.** This matches Opus's sensitivity unit (hidden-territory effect −0.017; `me3_only − quiet` unchanged on full mm10).

**Are the Cre regions excluded?**
- `composition.py` (O1), `crosstab.py`, `compartment_axis.py` (O3) and `temporal.py` (O2) do not exclude them. The megabase-map scripts (`map_intergenic.py`, `specific/regional_maps.py`) and `sensitivity/check_far.py` do.
- The lab consensus peak sets were **cut out of the Cre regions**. They have 0 peaks in chr8:30–43 Mb, the insertion site and Atoh1, while single-library calls have 28–328 peaks in the block ([D table](results/inline_checks_D_cre_peaks.tsv)).
- So 7.32 Mb of readable haplotype block (4.21 Mb quiet_inter, 3.11 Mb quiet_genic) is labelled quiet whatever its chromatin. Adding 0.125 Mb at the insertion site and 8.5 kb at Atoh1 gives 7.45 Mb of quiet territory in all Cre regions ([territory](results/cre_territory_H2AK119ubLate.tsv)). The block's quiet bins sit in the >500 kb distance stratum.
- The DiffBind overlays include 146 up, 5 down and 51 invariant peaks in the block.
- The block holds 0.49% of readable control fragments and 0.52% of mutant fragments.

**Rerun with the Cre regions removed** ([O1 code](code/cre_exclusion.py), [O1 effects](results/cre_date_effects_H2AK119ubLate.tsv), [O3 code](code/compartment_cre.py), [O3 summary](results/compartment_cre_ub_ring1b_summary.tsv), [O3 matched](results/compartment_cre_ub_ring1b_matched.tsv)). Both reruns are anchored to the archive:
- The `orig` pass reproduces `investigations/ub_composition/results/date_effects.tsv` exactly.
- The `with_cre` rows reproduce all 42 compared cells of `compartment/summary.tsv` and `matched_contrasts.tsv` for H2AK119ub and RING1B, with a maximum difference of 0 ([anchor](results/o3_anchor.tsv)).

The lab-index files place only 0.09–0.45% of fragments in lab-unreadable bins ([mask_genotype.tsv](results/mask_genotype.tsv)), as expected for alignments to that index.

| Analysis | Quantity | With Cre regions | Without |
|---|---|---:|---:|
| O1 | every class, mean over dates | — | shift ≤0.0035 |
| O1 | me3_only − quiet | −0.0006 | +0.0023 |
| O1 | ov_up | +0.7111 | +0.7117 |
| O3 | quiet by PC1 quintile, B→A | −0.388, −0.254, −0.093, −0.043, −0.134 | −0.388, −0.257, −0.093, −0.045, −0.141 |
| O3 | quiet >500 kb | −0.243 | −0.264 |
| O3 | matched me3_only − quiet, A / B | −0.148 / +0.212 | −0.144 / +0.214 |
| O3 | RING1B cells | — | shift ≤0.009 |

For quiet >500 kb, the block is 7.4 of 233.6 Mb of that stratum.

**Blacklists.** The lab `250123blacklist.bed` and ENCODE `mm10-blacklist.v2.bed` are likewise not excluded from the O1 classes. The rerun is in [cre_date_effects_H2AK119ubLate_blacklists.tsv](results/cre_date_effects_H2AK119ubLate_blacklists.tsv); its `nocre` rows mean "blacklists removed" ([log](logs/blacklist_exclusion_H2AK119ubLate.log)). Removing them shifts every O1 class mean by ≤0.0013 log2, and me3_only − quiet goes from −0.0006 to −0.0011.

## What I could not check

- The scripts that made the Epi consensus sets; the rules are reconstructed, not read.
- The exact DiffBind script version, DiffBind version, normalization and input libraries of the adult H2AK119ub run. The input BAMs are absent from EC2.
- Which public library (LateCtrl3 or LateCtrl4) is lab `240725 ctrl-1`. Date-level effects are invariant to it.
- Sex for adult H3K27ac LateMut1 from read ratios; Astra's track fingerprints are the identity evidence.
- O3 refits with full pairs for the P12 series. RING1B is done above; P12 class-level shifts are ≤0.008.
- The in-sample effect of the H3K27ac element universe on O2's adult H3K27ac effects.

## Proposed corrections

1. **`research/code/opus/bam_fragments.py`.** Replace `-f 66` plus `$9>0` with either of:
   - `samtools view -f 2 -F 0x900`, keeping `$9>0` records (one per pair, any read) and taking the left position;
   - the `pairs` route of `other_assays/code/bam_pairs.py`, which also gives pair-minimum MAPQ.

   Then rerun O2 `temporal.py`, `level_strata.py`, `p12_by_date.py`, `summit_profiles.py` and O3 `compartment_axis.py` for the P12 and RING1B series. Expected changes are ≤0.01 on group means and about +0.03 on control developmental changes. Correct the docstring.
2. **`composition.py`, `crosstab.py`, `compartment_axis.py`, `temporal.py`.** Relabel the Cre regions as unreadable, or exclude them, as the map scripts already do. The consensus peaks were Cre-subtracted, so this territory is not quiet by construction. The change in reported numbers is ≤0.02.
3. **Report wording.** Describe the H2AK119ub control class as "union of peaks in two of six control libraries" and the other sets as "bp in ≥2 control libraries". State that the adult H3K27me3, H3K4me3 and H2AK119ub sets include libraries that are also compared. Cite the held-out H2AK119ub check: ≤0.01 on reported classes, −0.03 on ub_other.
4. **DiffBind overlays.** State "full consensus peaks counted (`summits=TRUE`), FDR < 0.05, no fold cutoff, ctrl+mut pooled consensus, probably the 6 v 6 sheet". Convert starts to 0-based when reading as BED.

## Proposed register entries (for primary Opus to integrate)

- **UP1 (minor, reproduced).** `bam_fragments.py` keeps only read-1-leftmost pairs: 49.7–50.2% of 32 libraries.
  - Class effects change ≤0.012 log2.
  - O2 P12 canonical effects: +0.457 → +0.450 (ub) and −0.426 → −0.434 (ac).
  - O3 RING1B matched me3_only − quiet: −0.424 → −0.415.
  - Control developmental change +0.028 (ub) and +0.011 (ac). At unchanged elements ub goes +0.13 → +0.16, but the group contrast is unchanged.
  - Fix as above.
- **UP2 (minor, reproduced).** The Cre regions are not excluded from O1/O2/O3 classes, and because the consensus peaks were Cre-subtracted, 7.45 Mb sits in "quiet" (7.32 Mb of it in the chr8 block).
  - O1 shifts ≤0.0035.
  - O3 quiet >500 kb −0.243 → −0.264.
  - Matched contrasts shift ≤0.004.
- **UP3 (note, reproduced).** The H2AK119ub control consensus is the union of two control libraries. The in-sample selection effect is ≤0.012 on quiet and me3_only − quiet and −0.03 on ub_other (mean). The other consensus sets use ≥2 control libraries by bp.
- **UP4 (note; thresholds reproduced, run attribution a suspicion).** The DiffBind overlays are FDR < 0.05 with no fold cutoff. Counting on full peaks (`ap_ml_diffbind.R`, `summits=TRUE`) is probable. The input libraries are not identified. One-based starts are read as BED (≤1 bp).
- **UP7 (note, reproduced).** RING1B duplicate collapsing does not create the domain depletion: matched −0.415 deduplicated vs −0.460 with duplicates kept, on full pairs. The between-pair variation of the RING1B effect tracks the within-pair library-complexity gap (r = −1.00 over 4 pairs). The mean survives adjustment for that gap (about −0.60), but the per-pair heterogeneity is consistent with differences in IP enrichment.
- **UP5 (note).** PC1 orientation is A-positive on all chromosomes, libraries and ages. Replicates are 3 per genotype per age.
- **UP6 (note).** Lab mask: the readable share is +0.009 log2 higher in mutants (3 full-mm10 pairs). This lowers single-class lab-index effects by about 0.009 and leaves contrasts unchanged. The 2023-09-27 pair differs in digestion (median span 87 vs 132 bp). The download route has no detectable effect.

## Files

- `code/`: every script run.
- `logs/`: one log per run, with UTC start and exit lines. `audit_journal.log` is the session start.
- `results/`: all tables cited above.
- Scratch (MPL cache only): `/data2/codex/work/scratch/opus_audit/upstream/`.

Rerun any check with `/data2/codex/work/environments/astra/bin/python code/<script>.py` from this folder. Arguments are in each log's `CMD:` line.

`code/cre_exclusion.py` gained the `--mask`/`--tag` options after its first run (`logs/cre_exclusion_H2AK119ubLate.log`); its default behaviour is unchanged.

Two interactive checks were later consolidated into `code/inline_checks.py` and `code/fragment_parity.py`:
- read-1 TLEN signs on chr19 of `index_9_early_ctrl_2`: 188,438 positive, 188,472 negative;
- idxstats sex ratios.
