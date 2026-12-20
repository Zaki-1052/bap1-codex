# Review - Opus Audit - Code Delegates 2 - Overview

Source file: research/reviews/opus_audit/code_delegates_2/README.md
# Audit unit code_delegates_2: other_assays, spike and esc_control

Delegate of primary Opus, December 19, 2026, 16:13–19:50 UTC (a pause of about 2.7 h interrupted the work after 16:35; the audited folders did not change in that time). Line-by-line review of the code in three delegated folders under `research/investigations/ub_composition/`, with independent re-implementations of the numbers they report. All checks come after the outcomes were seen. Nothing was written outside this folder and `work/scratch/opus_audit/code_delegates_2/`. Every summary number below comes from a saved table; [readme_numbers.py](code/readme_numbers.py) ([output](results/readme_numbers.tsv)) derives the cross-table summaries.

## Question

Do bugs or unstated choices in `other_assays/` (RING1B, P12 H2AK119ub, adult and P12 H3K27me3 class shares, signal-to-noise scaling, Hox), `spike/` (E. coli carry-over) or `esc_control/` (Conway et al. 2021 ESC positive control) change a number that Opus reports? Requested checks: alignment and filter parity between the realigned H3K27me3 and the other libraries; sample identity and genotype labels against the saved public run table; spike and contaminant read assignment; ChIP-Rx formula and direction; signal-fraction algebra and stability; the interval method with four dates.

## Bottom line

1. **No coding bug in the three folders changes a reported number.** Independent code reproduces all 1,286 other_assays pair values (largest difference 5.2×10⁻⁴, rounding), all 20 spike libraries exactly (E. coli pairs, unique fragments, mouse denominator), the 14 ESC ChIP-Rx factors to 4×10⁻¹⁶, and the ESC domain-minus-quiet and active-minus-quiet contrasts within 0.008 by a different method. All 114 identity rows pass.
2. **Opus's own lab-BAM converter keeps half the pairs (minor; primary Opus code outside the three folders, so possibly also reported by `code_main` or `upstream`; other_assays/README.md already notes that TLEN > 0 alone halves the pairs).** `research/code/opus/bam_fragments.py` keeps read-1 records (`-f 66`) and then only `TLEN > 0`, so it drops pairs whose read 1 is the downstream mate (about half). The files in `work/retained/opus/fragments/` (P12 H2AK119ub, H3K27ac, H3K27me3; RING1B) feed `compartment_axis.py` (O3) and `temporal_order/code/temporal.py` (O2). Read-1 orientation is close to random: class-level pair effects change by at most 0.03 (means ≤0.011). Not quantified for the finer O2/O3 strata.
3. **Two interval statements depend on the unit (statistics, not code).** Date-level and library-level (log2 share ~ date + genotype) intervals disagree. Claims that something is *excluded* should rest on the wider one.
   * Adult H2AK119ub domains − quiet: date-level −0.001 [−0.053, +0.052] (t, 3 df); library-level 0.000 [−0.119, +0.120] (7 df). "Excludes more than about one-eighth of the ESC contrast" (−0.44/8 = −0.055) holds only on the date level; on the library level the exclusion is about one-quarter. Same-date control replicates differ by 0.22 in this contrast.
   * Adult H3K27me3 domain share: date-level −0.249 [−0.365, −0.134] (2 df) excludes zero; library-level −0.237 [−0.507, +0.032] (4 df) does not. Domains − quiet: −0.320 [−0.632, −0.007] versus −0.292 [−0.769, +0.185]. "4/4 pairs" is pairing-dependent: the other 2025-04-01 pairing gives 3/4 (one pair +0.04). Two same-date mutants differ by 0.36 in domain share. The active∩ub-up versus active∩no-call contrast (+0.66 [+0.28, +1.04]) and the ub-up gain (+0.56 [+0.39, +0.72]) hold on the library level (date level not computed), and the active contrast stays 4/4 under both pairings.
4. **RING1B: an unresolved conflict with the settle_ctrl3 deletion call (S2).** Scoring each 260810 mutant against all three same-date controls (so the result does not depend on index pairing), the scaled *gains* do not separate the two mutants without a detectable deletion from the deleted mut3 (ub-up +0.41, +0.43 vs +0.41; H3K27me3-only∩ub-up +0.92, +0.91 vs +0.67), while the scaled *losses* do (Hox −0.27, −0.35 vs −0.65; ub-down −0.14, −0.19 vs −0.39; domains +0.03, −0.03 vs −0.25). Without any scaling model, mut1 and mut2 have higher raw ub-up enrichment (3.90, 4.12) than all three controls (3.03–3.39); with two libraries against three, about 1 in 10 orderings would do that by chance. mut1/mut2 also have a Math1-Cre insertion-site density above all three same-date controls (1.74, 1.59 vs 0.76–0.95; settle_ctrl3/cre_marker.tsv), though the deleted mut3 is lower (1.24) and settle_ctrl3 notes that this marker depends on enrichment. ring1b_propagation/results/deletion_retention_overdispersed.tsv gives overdispersed retention intervals of 0.28–2.06 (mut1) and 0.26–3.37 (mut2), and its opus_pair_summary.tsv reproduces the group means used here. Readings: (a) they are recombined mutants and the deletion test (6–40 core reads per library; "unresolved" after duplicate collapsing in genotype_sweep_chromatin) is underpowered; (b) they are Cre-positive heterozygotes or partly recombined (retention intervals include about 0.6); (c) the gain pattern is not Bap1-dependent. Restating RING1B from pairs 3 and 4 alone does not resolve this.
5. **ESC sensitivity omitted from the report.** The H3K27me3 domain values −0.12 and +0.23 (OPUS_REPORT.md:41, hypotheses.md:614) are the published ChIP-Rx scale, fly spike with the input fly/mouse term (+0.308 log2 on every KO/WT value). With IP fly reads alone they are −0.43 and −0.08; the esc_control README discloses this, the report does not. The share fall (−0.58, −0.36) exceeds the calibrated change on both scales, so the point survives; "compatible with flat domains" (hypotheses.md:614) depends on the input term.
6. **Parity, identity and assignment are sound.** Same index, same 500 bp fragment cap, same MAPQ/dedup rule; chunked and unchunked realignment byte-identical; on the same 2,000,000 read pairs of two P12 H3K27me3 libraries the lab-BAM and realignment routes give genotype contrasts within 0.0074 log2. No spike E. coli pair has any mm10 alignment; all 154 species-by-library counts (including the 105 *cre* pairs in H2AK119ubLateCtrl3) and all pUC19 237/309 junction counts reproduce exactly.

## Inputs (read-only)

| Input | Path |
|---|---|
| Delegated code and results | `/data2/codex/research/investigations/ub_composition/{other_assays,spike,esc_control}/` |
| 50 bp class labels | `/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz` |
| Fragment parquets | `/data2/codex/work/retained/fragments/SRR*.parquet` (adult H2AK119ub); `/data2/codex/work/retained/polycomb/fragments/` and `/data2/codex/work/retained/opus/fragments_me3_adult/` (adult H3K27me3); `/data2/codex/work/retained/polycomb/bam_fragments/{Ring1B*,H3K27me3Early*}.parquet`; `/data2/codex/work/scratch/opus/other_assays/fragments/H2AK119ubEarly*.parquet`; `/data2/codex/work/retained/opus/fragments/` (Opus's half files) |
| Spike | `/data2/codex/work/scratch/opus/spike/{bam,logs,refs}/` |
| ESC | `/data2/codex/work/retained/polycomb/conway/full/aligned/*.parquet`, `/data2/codex/work/retained/polycomb/conway/peaks/GSM49588{05,08,14}.bed.gz`, `/data2/codex/research/investigations/polycomb/results/{conway_ev_scales,conway_libraries}.tsv` |
| Public run table | `/data2/codex/research/investigations/fragments/results/public_metadata.tsv` |
| Parity test | `/data2/rs_256/workdir/aligned.aug10/sorted/P12/sorted_H3K27me3Early{Ctrl1_SRR37101508,Mut1_SRR37101606}_aligned_reads.bam`; public submitter FASTQs (first 2,000,000 records) |
| IgG track | `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw` |
| Deletion calls | `/data2/codex/research/reviews/opus_audit/settle_ctrl3/`, `/data2/codex/research/reviews/opus_audit/genotype_sweep_chromatin/` |

The recounts reuse the same label array and fragment files as the originals, so they test arithmetic, filters and summaries, not the class definitions or upstream alignments (other units cover those).

## Method and results

### 1. other_assays

**Code reviewed line by line:** `align_me3.py`, `bam_pairs.py`, `counts.py`, `summarize_other.py`, `snr_diagnostic.py`, `class_overlay.py`, `class_overlay_snr.py`, `hox.py`, `key_numbers.py`, `verify_me3_identity.py`, `run_all.sh`, and Astra's `pairs.cpp` and `align.py` that they reuse. No defect. Not reviewed: `figure.py`, `compact_prefixes.py` (plotting and a one-off table compaction). Checked: midpoint `(left + span//2)//50` and clamping; dedup on (chrom, left, span) as in the reference; MAPQ = minimum of both mates; `pairs.cpp` rejects secondary/supplementary records and unpaired names; closure; signal-to-noise algebra; Hox territory on readable bins.

**Independent recount** ([recount_other_assays.py](code/recount_other_assays.py) → [recount_cells.tsv](results/recount_cells.tsv); [compare_other_assays.py](code/compare_other_assays.py) → [recount_vs_original.tsv](results/recount_vs_original.tsv), [log](logs/compare_other_assays.log)). Numpy dedup on a packed key; Hox regions rebuilt from GENCODE; 44 libraries. 1,286 values agree within 5.2×10⁻⁴. Reproduced: adult H3K27me3 domains −0.237, ub-up +0.555, active +0.641, quiet +0.055, active∩ub-up +1.136 vs active∩no call +0.477, adj domains −0.205; RING1B adj ub-up +0.397, Hox −0.343, ub-down −0.203, domains −0.051; Hox adj adult H2AK119ub −1.164, P12 H2AK119ub −0.881, P12 H3K27me3 −0.271, adult H3K27me3 −0.016. The first comparison ran before the recount had written its table and failed ([log](logs/compare_other_assays_attempt1_failed_recount_not_finished.log)).

**Identity** ([identity_checks.py](code/identity_checks.py), [table](results/identity_checks.tsv), [log](logs/identity_checks.log)): 114 rows, 0 failures. 40 manifest rows with an SRR match the public table on name, genotype (xml_title), date, sex and age; 16 RING1B rows have no public record (labels from BAM names only); 26 spike rows match on name, genotype, date, sex and spots; 24 sha256 checks (both copies of the 8 adult H3K27me3 parquets, the 8 P12 H2AK119ub parquets) match their records; all 8 P12 lab BAMs carry only their own SRR in read names.

**Opus's half files** ([fragment_copies.py](code/fragment_copies.py) → [fragment_copies.tsv](results/fragment_copies.tsv); [half_fragments.py](code/half_fragments.py) → [effects](results/half_fragments_effects.tsv), [orientation bias](results/half_fragments_orientation_bias.tsv), [log](logs/half_fragments.log)). `work/retained/opus/fragments/` is not a copy of the other_assays inputs: rows are 49.7–50.2% of the full files (H2AK119ubEarlyCtrl1 6,848,296 vs 13,686,703), unique MAPQ≥30 fragments 50–76% (more for the heavily duplicated RING1B libraries). Cause: `research/code/opus/bam_fragments.py` lines 5–6 and 25 (`-f 66` then `$9>0`); the docstring's "to count each pair once" is already achieved by `-f 66`. Splitting the full files by read-1 orientation, shares differ by ≤0.010 log2 per class or overlay (Hox up to 0.065, small counts). Mean pair effects from the half files differ from the full files by ≤0.011 (RING1B active −0.230 vs −0.237, ub-up +0.071 vs +0.061); single pairs by ≤0.03.

**Filter parity** ([route_filters.tsv](results/route_filters.tsv); [route_parity.sh](code/route_parity.sh), [route_parity_compare.py](code/route_parity_compare.py), [log](logs/route_parity_compare.log), [effects](results/route_parity_effects.tsv)). All routes: same hard-masked lab index, maximum span 500 (Bowtie 2 default), MAPQ≥30 and dedup at counting; minimum span 20–21 (fastp) versus 25 (Trimmomatic). The polycomb delegate's chunked realignment and other_assays' unchunked one are byte-identical. On the first 2,000,000 read pairs of P12 H3K27me3 Ctrl1 and Mut1, all 892,976 and 892,544 read-1 names present in both routes map within 200 bp (76–82% at the identical base; trimming shifts the rest), so lab names `SRRxxx.N` are record N of the submitter FASTQ. Shares differ between routes by ≤0.009 log2 per library; genotype contrasts by ≤0.0074 (Hox), ≤0.0054 (bivalent), ≤0.003 elsewhere.

**Signal-to-noise (`adj`) algebra and stability** ([pairing_overlay_sensitivity.py](code/pairing_overlay_sensitivity.py), [snr_background_shape.py](code/snr_background_shape.py), [null_pairs.py](code/null_pairs.py)).
* *Pairing.* adj separates into per-library terms, so its mean over pairs is identical under every within-date pairing ([summary](results/pairing_sensitivity_summary.tsv)). Sign counts change: RING1B domains 1/4–3/4 negative; adult H3K27me3 raw domains 4/4 or 3/4.
* *Overlay basis.* ov_up/ov_down shares and territory include fragments and bins labelled unreadable, unlike classes, cells and Hox. Readable-only changes adj by ≤0.019 (RING1B ub-up +0.397 → +0.398, ub-down −0.203 → −0.200), except P12 H3K27me3 ub-up (+0.954 → +1.081) where the enrichment ≥1.5 filter admits two pairs instead of one.
* *Background shape and anchor.* Replacing uniform territory by the cerebellar IgG profile, or anchoring on quiet_genic or quiet_inter, moves RING1B adj by up to 0.15: ub-up +0.36 to +0.55, Hox −0.19 to −0.38, ub-down −0.06 to −0.25, domains −0.10 to +0.09 ([means](results/snr_background_shape_means.tsv)). ub-up, Hox and bivalent∩ub-down keep their sign; ub-down and domains are anchor-sensitive. The IgG track's provenance is uncertain (O5).
* *Same-genotype null* ([null_pairs.tsv](results/null_pairs.tsv), [summary](results/null_pairs_abs_summary.tsv)). Within-date same-label comparisons give mean |adj| 0.006–0.313 across assays and cells (RING1B 0.017–0.252).

### 2. spike

**Code reviewed:** `align_library.sh`, `summarize_spike.py`, `expansion_stats.py`, `expansion_sensitivity.py`, `share_matrix.py`, `dup_check.py`, `check_pairs.py`, `make_combined.py`, `extra_diagnostics.py`, `run_expansion.sh`, `run_expansion_sra_retry.sh`, `fetch_head.sh`, `fetch_range.sh`, `fetch_sra.sh`, `flowcells.sh`. No defect. Direction correct (higher mutant mouse/E. coli = more mouse DNA per unit of carry-over). Contig names written by `make_combined.py` (`ecoli_MG1655`, `yeast_*`, `fly_*`) match `ECOLI` and `species()` in `summarize_spike.py`. SRA-route heads are the first N spots from `fastq-dump -X N --split-files` after an md5 check against the NCBI record; spot order equals submitter record order (the parity test in section 1 shows SRR spot N = submitter record N for two P12 libraries), so SRA-route and submitter-route heads are comparable. `run_expansion.sh` reads the SRA URL and md5 from columns 11/12 after the documented fix.

**Independent recount** ([recount_spike.py](code/recount_spike.py), [libraries](results/spike_recount_libraries.tsv), [date differences](results/spike_recount_date_differences.tsv), [log](logs/recount_spike.log)). All 20 libraries reproduce exactly. Assignment is insensitive: no E. coli pair has any mm10 alignment ("no mate aligned to mm10" = primary in every library); margin ≥0 = margin ≥12; MAPQ 0 adds 0.35–0.96%; no mask adds 0.87–1.92%. H2AK119ub date mean +0.2252 (variants +0.2240 to +0.2260; unique fragments +0.198); H3K27me1 −0.295. [recount_spike_contigs.py](code/recount_spike_contigs.py) ([species](results/spike_recount_species.tsv), [junctions](results/spike_recount_junctions.tsv), [log](logs/recount_spike_contigs.log)) reproduces all 154 species-by-library primary counts and all pUC19 junction counts, including *cre* 105 pairs in H2AK119ubLateCtrl3 against 41–96 in the six mutants.

**References.** All 14 present files match the research copy of `spike/refs/checksums.md5` ([log](logs/spike_refs_md5_research_copy.log)). The scratch copy `work/scratch/opus/spike/refs/checksums.md5` (written 10:15:43) is stale for dm6.fa.gz and sacCer3.fa.gz ([log](logs/spike_refs_md5.log)); note only.

**Four-date interval** ([four_date_intervals.py](code/four_date_intervals.py), [table](results/four_date_intervals.tsv)). The reported t(3) interval −0.077 to +0.527 recomputes exactly; precision-weighted +0.250 [−0.036, +0.536]; leave-one-date-out +0.159 to +0.306; exact sign-flip p 0.25 (floor 0.125). "Cannot resolve 0 vs +0.16 vs +0.3–0.4" stands.

**Suspicion, not a defect.** Three of four 2025-05-14 H2AK119ub libraries have 852–918 E. coli pairs and one 628; *cre* pairs in controls (0–8) show some lane bleed. If low-level E. coli on that date came partly from other libraries on the lane, that date's difference (+0.177) would not measure reaction carry-over. Not testable here; it does not change "cannot resolve".

### 3. RING1B and the deletion call

[ring1b_pooled_controls.py](code/ring1b_pooled_controls.py) → [pooled](results/ring1b_pooled_controls.tsv), [raw enrichment](results/ring1b_raw_enrichment.tsv), [log](logs/ring1b_pooled_controls.log); [ring1b_by_deletion.py](code/ring1b_by_deletion.py) → [by pair](results/ring1b_by_deletion.tsv).

| 260810 mutant scored against ctrl1–3 (mean [min, max]) | mut1 (no deletion detected) | mut2 (no deletion detected) | mut3 (deleted) |
|---|---:|---:|---:|
| R_quiet (signal fraction ratio) | 0.99 [0.86, 1.08] | 1.05 [0.91, 1.14] | 0.55 [0.47, 0.59] |
| adj ub-up | +0.41 [+0.31, +0.50] | +0.43 [+0.34, +0.53] | +0.41 [+0.32, +0.51] |
| adj H3K27me3-only∩ub-up | +0.92 | +0.91 | +0.67 |
| adj bivalent∩ub-down | −0.45 | −0.53 | −0.63 |
| adj Hox | −0.27 [−0.49, −0.12] | −0.35 [−0.57, −0.20] | −0.65 [−0.87, −0.50] |
| adj ub-down | −0.14 | −0.19 | −0.39 |
| adj domains | +0.03 | −0.03 | −0.25 |
| raw domain share | +0.01 | +0.02 | −0.93 |

Raw enrichment over territory at ub-up: ctrl1–3 3.25, 3.39, 3.03; mut1 3.90, mut2 4.12, mut3 2.61. Ratio of ub-up to ub-down enrichment: controls 0.20–0.26, mut1 0.31, mut2 0.32, mut3 0.41, 260430 ctrl 0.26 and mut 0.35. Same-date control–control comparisons give |adj ub-up| 0.09–0.19. The single 260430 pair (deleted) gives ub-up +0.34 and Hox −0.10. Cre insertion-site density (settle_ctrl3/cre_marker.tsv): mut1 1.74, mut2 1.59, mut3 1.24 versus 260810 controls 0.76–0.95 (enrichment-dependent marker). ring1b_propagation reports the same deleted/undeleted group means (opus_pair_summary.tsv: adj ub-up +0.376 vs +0.419, Hox −0.342 vs −0.344) and overdispersed retention intervals that include both intact and deleted values for mut1 and mut2. Interpretation: see bottom line 4. This needs the lab genotype records.

### 4. esc_control

**Code reviewed:** `esc_composition.py`, `summarize_esc.py`. No defect. Not reviewed: `figure_esc.py`.

**ChIP-Rx** ([check_chiprx.py](code/check_chiprx.py), [factor check](results/chiprx_factor_check.tsv), [effects](results/chiprx_input_term_effects.tsv)). For all 14 libraries rx_factor = 10⁶·fly(input)/[fly(IP)·mouse(input)] with each genotype's single input (WT GSM4958823, KO GSM4958824). The KO has fewer IP fly reads per mouse read, so KO rises, as published. The input term is log2(42.77/34.56) = +0.308 on every KO/WT value. The chosen roster (`conway_libraries.tsv`) contains no second-submission EV input, and `polycomb/conway_record.md` states the paper used one input per cell line, so reusing it for rep2 follows the published method, while the rep2 spike proportion differs (WT H3K27me3 fly 102,142 vs 38,689).

| H3K27me3 domains, log2 KO/WT | rep1 | rep2 |
|---|---:|---:|
| share | −0.582 | −0.355 |
| ChIP-Rx with input term (called "fly-calibrated") | −0.123 | +0.227 |
| IP fly only | −0.431 | −0.081 |

**Independent contrasts** ([esc_recount.py](code/esc_recount.py), [contrasts](results/esc_recount_contrasts.tsv)): base-resolution midpoint tests, no bin painting, no mask. H2AK119ub domains − quiet −0.426/−0.451 (reported −0.427/−0.452); active − quiet +0.828/+0.409 (+0.824/+0.407); H3K27me3 domains − quiet −0.521/−0.253 (−0.523/−0.252).

### 5. Intervals by unit

[library_level_contrast.py](code/library_level_contrast.py) ([table](results/library_level_contrast.tsv)), [library_level_all.py](code/library_level_all.py) ([table](results/library_level_all.tsv)), [me3_active_pairings.py](code/me3_active_pairings.py) ([table](results/me3_active_pairings.tsv)), [readme_numbers.py](code/readme_numbers.py).

| Quantity | Date-level [t 95%] | Library-level [t 95%] |
|---|---|---|
| Adult H2AK119ub domains − quiet | −0.001 [−0.053, +0.052] (3 df) | 0.000 [−0.119, +0.120] (7 df); without Ctrl3 −0.029 [−0.141, +0.083] |
| Adult H2AK119ub active − quiet | +0.494 | +0.490 [+0.345, +0.635] |
| Adult H2AK119ub Hox share | | −0.632 [−0.779, −0.484] |
| Adult H3K27me3 domain share | −0.249 [−0.365, −0.134] (2 df) | −0.237 [−0.507, +0.032] (4 df) |
| Adult H3K27me3 domains − quiet | −0.320 [−0.632, −0.007] | −0.292 [−0.769, +0.185] |
| Adult H3K27me3 active∩up − active∩none | | +0.659 [+0.277, +1.041] |
| Adult H3K27me3 ub-up share | | +0.555 [+0.391, +0.718] |
| P12 H2AK119ub Hox share | | −0.445 [−0.562, −0.327] |

## What I could not check

* Class labels, peak sets and the readable mask (shared upstream input).
* The effect of the half files on the finer O2 element sets and O3 compartment × distance strata (only class-level effects were compared).
* Lab-BAM versus realignment parity beyond two P12 H3K27me3 libraries and 2,000,000 pairs.
* Lane bleed of E. coli in the 2025-05-14 batch; nuclei input per reaction.
* The genotypes of Ring1Bmut1 and Ring1Bmut2.
* Whether the Conway second-submission IPs share the first submission's chromatin and spike mix.

## Proposed corrections (with locations)

1. `esc_control/README.md:11`, its proposed entry at line 115, and `memory/hypotheses.md:549`: state both intervals for domains − quiet (date-level [−0.053, +0.052]; library-level [−0.12, +0.12]) and base the exclusion on the wider one ("excludes contrasts more negative than about one-quarter of the ESC value").
2. Adult H3K27me3 domain loss. `memory/hypotheses.md:579` ("in all four pairs", "each 4/4 negative") and `other_assays/README.md` (Bottom line 3, "falls in 4/4 pairs"): replace the pair counts by "3/3 dates; date-level −0.25 [−0.37, −0.13], library-level −0.24 [−0.51, +0.03]". `OPUS_REPORT.md:40` and `:116` give per-pair values and "4 pairs, 3 dates" without a count; add both intervals, and qualify "robust to nulls" (:116) by the library-level interval. `OPUS_REPORT.md:117` (active∩ub-up vs no call, 4/4) needs no change: it stays 4/4 under the alternative pairing.
3. `OPUS_REPORT.md:41` and `memory/hypotheses.md:614`: "ChIP-Rx-calibrated (fly spike with input correction)" for −0.12/+0.23; add −0.43/−0.08 with the IP spike alone; drop "compatible with flat domains" or qualify it as depending on the input term.
4. `OPUS_REPORT.md:63`, `:120`, `:167` and register item S2: report RING1B per mutant against pooled controls (section 3), and record the conflict between the deletion call and the RING1B gain pattern as unresolved pending lab genotypes.
5. `research/code/opus/bam_fragments.py`: drop the `$9>0` filter (use both TLEN signs as `other_assays/code/counts.py` does) or note that the files are a read-1-orientation half; regenerate `work/retained/opus/fragments/` and rerun `compartment_axis.py` and `temporal.py` if the finer strata are kept. Expected class-level change ≤0.03.
6. `other_assays/README.md`: note that adj means are pairing-invariant while "n/4 negative" counts are not, and that ov_* shares include unreadable bins (≤0.02 except where the enrichment filter changes n).

## Proposed register entries (primary to integrate into hypotheses.md)

* **CD2-1 (statistics, major).** Four-date intervals for share contrasts are narrower than library-level intervals; the ESC "one-eighth" exclusion becomes about one-quarter on the library level. results/library_level_contrast.tsv, results/readme_numbers.tsv.
* **CD2-2 (statistics, minor).** Adult H3K27me3 domain loss: "4/4 pairs" pairing-dependent; date-level interval excludes zero, library-level does not. results/me3_active_pairings.tsv, results/readme_numbers.tsv.
* **CD2-3 (interpretation, major, unresolved).** RING1B scaled gains are as large in the two mutants without a detectable deletion as in the deleted one; scaled losses are smaller; raw ub-up enrichment of both exceeds all three controls; both have a Cre insertion-site density above the controls. Restricting to pairs 3+4 moves raw domains from −0.31 to −0.57 and raw Hox from −0.66 to −0.93, while scaled ub-up stays +0.38 (vs +0.40) and scaled Hox −0.34 (vs −0.34). results/ring1b_pooled_controls.tsv, results/ring1b_raw_enrichment.tsv, results/ring1b_by_deletion.tsv.
* **CD2-4 (reporting, minor).** The report quotes the published ChIP-Rx scale (fly spike with input term) for ESC H3K27me3 domains (−0.12/+0.23) and omits the IP-fly-only sensitivity (−0.43/−0.08) that esc_control discloses; "compatible with flat domains" depends on the input term. results/chiprx_input_term_effects.tsv.
* **CD2-5 (code, minor; may overlap code_main/upstream).** `research/code/opus/bam_fragments.py` keeps only TLEN>0 read-1 records (half the pairs); class-level pair effects change ≤0.03, means ≤0.011. results/half_fragments_effects.tsv.
* **CD2-6 (notes).** other_assays, spike and ESC numbers reproduced by independent code; route parity ≤0.0074; overlay basis ≤0.019; background shape/anchor sensitivity of adj ≤0.15; stale scratch checksum file.

## Rerun

```bash
cd /data2/codex/research/reviews/opus_audit/code_delegates_2
P=/data2/codex/work/environments/astra/bin/python
$P -u code/recount_other_assays.py && $P code/compare_other_assays.py
$P code/pairing_overlay_sensitivity.py; $P code/snr_background_shape.py; $P code/null_pairs.py
$P code/ring1b_by_deletion.py; $P code/ring1b_pooled_controls.py
$P code/library_level_contrast.py; $P code/library_level_all.py; $P code/me3_active_pairings.py
$P -u code/recount_spike.py; $P -u code/recount_spike_contigs.py; $P code/four_date_intervals.py
(cd /data2/codex/work/scratch/opus/spike/refs && md5sum -c /data2/codex/research/investigations/ub_composition/spike/refs/checksums.md5)
$P code/check_chiprx.py; $P code/esc_recount.py
$P code/identity_checks.py; $P -u code/fragment_copies.py; $P -u code/half_fragments.py
L=/data2/rs_256/workdir/aligned.aug10/sorted/P12
bash code/route_parity.sh H3K27me3EarlyCtrl1 SRR37101508 <url1> <url2> $L/sorted_H3K27me3EarlyCtrl1_SRR37101508_aligned_reads.bam 2000000
bash code/route_parity.sh H3K27me3EarlyMut1 SRR37101606 <url1> <url2> $L/sorted_H3K27me3EarlyMut1_SRR37101606_aligned_reads.bam 2000000
$P code/route_parity_compare.py
$P code/readme_numbers.py
```
URLs are the url1/url2 columns of `public_metadata.tsv`. Logs with UTC timestamps are in [logs/](logs/). Scratch: `/data2/codex/work/scratch/opus_audit/code_delegates_2/parity/` (regenerable).
