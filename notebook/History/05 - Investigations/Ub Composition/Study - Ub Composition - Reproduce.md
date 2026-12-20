<!-- research/investigations/ub_composition/REPRODUCE.md -->
# Rerunning the H2AK119ub composition study (Opus O1–O5)

Software used (EC2, December 19, 2026): Python 3.12.16 from `work/environments/astra` with numpy 2.3.5, pandas 2.3.3, pyarrow 20.0.0, scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2, bioframe 0.8.0, pyBigWig 0.3.30. samtools 1.22 and bowtie2 2.5.4 come from `work/environments/mariner_env`. Delegated folders document their own extra tools in their README files. The closing-audit reruns used the same environments; these versions were rechecked at 21:35 UTC and are unchanged.

Inputs are listed in [../../manifests/inputs.tsv](../../manifests/inputs.tsv). The main ones are:
- the public-read fragment parquets in `work/retained/fragments/` (Astra; see [../fragments/README.md](../fragments/README.md));
- the Opus fragment parquets from lab BAMs in `work/retained/opus/fragments/` (P12 H2AK119ub, H3K27ac and H3K27me3; adult RING1B; see step 3);
- the adult H3K27me3 fragment parquets in `work/retained/opus/fragments_me3_adult/` (step 8);
- the lab control peak BEDs under `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`;
- the DiffBind full peaks in `repos/early-modality/data/PI/adult/`;
- the lab's hard-masked mm10 FASTA and the plotted tracks under `/data/rs_256/genomewide_plots/`;
- Astra's oriented PC1 table `work/retained/contacts/pc1_bins.parquet`;
- the two cerebellar IgG BigWigs `/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_{ctrl,mut}.bw` (step 10; both Bap1-intact, see the manifest row);
- for panel C of the main figure, the closing-audit matched-density table `research/reviews/opus_audit/code_delegates_1/verify/results/v7_density_unit_summary.tsv`.

Scripts use absolute paths under `/data2/codex/`, so a rerun on another machine needs those paths edited (inputs and the output folder). An export with `git archive` would write into this tree. Run from this folder with `P=/data2/codex/work/environments/astra/bin/python` and `export MPLCONFIGDIR=/data2/codex/work/cache/mpl`.

```bash
# 1. Class labels (about 30 s) and class shares per library
$P -B code/composition.py --build
for m in H2AK119ubLate H3K27acLate H3K4me3 H3K27me1Late; do $P -B code/composition.py --pattern "^$m" --out results/counts_$m.tsv; done
$P -B code/summarize.py results/counts_H2AK119ubLate.tsv results/counts_H3K27acLate.tsv results/counts_H3K4me3.tsv results/counts_H3K27me1Late.tsv
$P -B code/crosstab.py
# 2. Lab scale from the plotted tracks; offsets and 99th percentiles in every mark
$P -B code/verify_lab_scale.py
$P -B code/lab_scale_other_marks.py
$P -B code/p99_other_marks.py
# 3. P12 and RING1B fragments from lab BAMs (needed for step 4 and for ../temporal_order)
#    Converter: ../../code/opus/bam_fragments.py (fixed December 19 to keep every proper pair).
#    Job list: ../../reviews/opus_audit/fix_rerun/results/jobs_all.txt (= work/retained/opus/fragments/jobs*.txt).
FR=/data2/codex/research/reviews/opus_audit/fix_rerun
bash $FR/code/run_bam_fragments.sh $FR/results/jobs_all.txt /data2/codex/work/scratch/opus_audit/fix_rerun/fragments_staging
#    then move the 32 staged parquets into work/retained/opus/fragments/ (see fix_rerun README, "Swap")
# 4. Compartment and distance strata; matched contrasts
for m in ub ac k4 me1 me3 ring1b; do $P -B code/compartment_axis.py $m; done
$P -B code/compartment_summary.py
$P -B code/compartment_matched.py
# 5. Megabase map checks (use specific/results/regional_maps_1mb_by_date.tsv.gz from specific/)
$P -B code/map_density_residual.py; $P -B code/map_gc.py; $P -B code/map_pc1.py
$P -B code/map_rna.py; $P -B code/map_rna_adjusted.py; $P -B code/map_intergenic.py
# 6. Temporal order and activity scaling (also feeds panel D)
(cd ../temporal_order && $P -B code/temporal.py && $P -B code/p12_by_date.py && $P -B code/level_strata.py && $P -B code/summit_profiles.py)
# 7. Main figure
$P -B code/figure_main.py
# 8. Adult H3K27me3: realignment from public FASTQs (other_assays/code/align_me3.py; outputs were moved to
#    work/retained/opus/fragments_me3_adult/), peak-selection check, Hox scaling check and Polycomb figure
$P -B code/me3_selection_check.py
$P -B code/figure_polycomb.py
$P -B code/hox_snr_check.py
# 9. Megabase map refit with the gene's own peak term; uniform-background bound (O4)
$P -B code/map_intergenic_rna_own.py
for t in 0.45 0.55 0.65; do $P -B code/background_bound.py $t; done
# 10. IgG background shape (O5) and background-reference checks
$P -B code/igg_background.py
$P -B code/background_reference.py
```

Each delegated folder (`verify/`, `sensitivity/`, `esc_control/`, `lab_trace/`, `specific/`, `other_assays/`, `spike/`) has its own README with rerun commands, failed attempts and checks. The red-team review is in [../../reviews/opus_redteam/](../../reviews/opus_redteam/README.md). Logs for every primary step are in [logs/](logs/).

## Closing-audit fixes and reruns (December 19, 20:24–21:21 UTC)

The closing audit ([summary](../../reviews/opus_audit/SUMMARY.md), [register](../../reviews/opus_audit/README.md)) found defects in Opus code. They were fixed in place and every dependent step was rerun ([fix_rerun](../../reviews/opus_audit/fix_rerun/README.md)). No quoted number changed sign.

- **Fragment files.** The first `bam_fragments.py` kept only read-1 records with TLEN > 0, a random half of the proper pairs. The 32 files in `work/retained/opus/fragments/` (P12 H2AK119ub, H3K27ac and H3K27me3; adult RING1B) were regenerated with the fixed converter and now hold every proper pair, with an added `tlen_pos` column. The swap was logged at 21:00:32 UTC ([commands.log](../../reviews/opus_audit/fix_rerun/logs/commands.log)); the reruns finished at about 21:21 UTC. The half-pair originals are kept in `work/retained/opus/fragments_halfpair_superseded/` with a README. To reproduce a number recorded before the swap, point the script at that folder. Checksums: [full-pair](../../reviews/opus_audit/fix_rerun/results/md5_fullpair_fragments.txt), [half-pair](../../reviews/opus_audit/fix_rerun/results/md5_halfpair_superseded_fragments.txt). Validation: [fragments_validation.tsv](../../reviews/opus_audit/fix_rerun/results/fragments_validation.tsv).
- **Estimators.** `../temporal_order/code/temporal.py` now computes the control developmental change from held-out-date adult controls. `../temporal_order/code/level_strata.py` now takes the H3K27ac level and change from different collection dates, as in panel D.
- **Lab-scale offsets.** `code/p99_other_marks.py` summed in float32 and paired two H3K27me3 tracks with the wrong dates. Both were fixed; the old tables are `results/superseded/p99_other_marks*.float32_swapped.tsv`.
- **Old outputs.** Every overwritten result, log and figure was first copied with the suffix `.halfpair` to `superseded/` folders beside it: `results/`, `logs/`, `figures/`, `compartment/` and `../temporal_order/{results,logs}/`.

```bash
FR=/data2/codex/research/reviews/opus_audit/fix_rerun; P=/data2/codex/work/environments/astra/bin/python
bash $FR/code/run_bam_fragments.sh $FR/results/jobs_all.txt /data2/codex/work/scratch/opus_audit/fix_rerun/fragments_staging
$P -B $FR/code/validate_fragments.py $FR/results/jobs_all.txt /data2/codex/work/retained/opus/fragments_halfpair_superseded \
   /data2/codex/work/retained/opus/fragments /data2/codex/work/scratch/opus_audit/code_main/fragments_fixed $FR/results/fragments_validation.tsv
bash $FR/code/run_reruns.sh all       # temporal -> compartment -> figures -> checks (temporal_audit, ring1b_260810, compare_outputs)
bash $FR/code/replay_other_assays.sh /data2/codex/work/scratch/opus_audit/fix_rerun/other_assays_replay   # needs a copy of other_assays code, manifests and counts
$P -B $FR/code/level_strata_devac_leak.py $FR/results/level_strata_devac_leak.tsv
```

`compare_outputs.py` compares the in-place outputs with the `.halfpair` copies, so it is meaningful only while those copies exist. Note that `run_reruns.sh figures` regenerates the figures with the current figure scripts (see below), not the versions used at 21:00 UTC. After the figure revisions, two fix_rerun checks are expected to differ: the `compare_outputs.py` guard "figure_polycomb_data.tsv identical" (the table now has 36 rows and panel C holds the 260810 means), and the two RING1B rows of `fix_rerun/verify/code/compare_reported.py`, which compare panel C with a four-pair mean. Compare against `results/superseded/figure_polycomb_data.tsv.preaudit` instead. All other figure data, including `figure_panelD.tsv`, are byte-identical.

## Figure revisions after the audit (December 19, about 21:45 UTC)

Both figure scripts were edited for labels, the RING1B panel and the panel C equal-density row only. No analysis was rerun; the one new input is the audit table for that row. The previous outputs are kept as `figures/superseded/*.preaudit` and `results/superseded/figure_polycomb_data.tsv.preaudit`; the previous render logs as `logs/superseded/figure_{main,polycomb}.log.preaudit`. The current `logs/figure_main.log` and `logs/figure_polycomb.log` record the final renders at 21:45 UTC. Change log, diffs and earlier render attempts: [docfix](../../reviews/opus_audit/docfix/README.md).

- `code/figure_polycomb.py`: the RING1B panel (C) uses the three 260810 pairs that Cole designated; the 260430 pair is drawn as open markers and excluded from the mean. The caption states that raw RING1B shares follow a signal-fraction difference between pairs and should not be read as Bap1 effects. The 260430 rows in `results/figure_polycomb_data.tsv` are labelled "Sensitivity: …" so that the panel C rows stay unique.
- `code/figure_main.py`: the panel B note names the bins it shows (outside control H3K27me3 and DiffBind H2AK119ub peaks, including flank, active and other ub-peak bins). Panel C's row labels say "unmarked", as in OPUS_REPORT.md, and its equal-density row now reads the closing-audit table above and shows the reconciled range −0.28 to −0.41.
