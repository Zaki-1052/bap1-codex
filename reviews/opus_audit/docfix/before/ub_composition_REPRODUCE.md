<!-- research/investigations/ub_composition/REPRODUCE.md -->
# Rerunning the H2AK119ub composition study (Opus O1–O3)

Software used (EC2, December 19, 2026): Python 3.12.16 from `work/environments/astra` with numpy 2.3.5, pandas 2.3.3, pyarrow 20.0.0, scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2, bioframe 0.8.0, pyBigWig 0.3.30. samtools 1.22 and bowtie2 2.5.4 come from `work/environments/mariner_env`. Delegated folders document their own extra tools in their README files.

Inputs are listed in [../../manifests/inputs.tsv](../../manifests/inputs.tsv). The main ones are:
- the public-read fragment parquets in `work/retained/fragments/` (Astra; see [../fragments/README.md](../fragments/README.md));
- the lab control peak BEDs under `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/`;
- the DiffBind full peaks in `repos/early-modality/data/PI/adult/`;
- the lab's hard-masked mm10 FASTA and the plotted tracks under `/data/rs_256/genomewide_plots/`;
- Astra's oriented PC1 table `work/retained/contacts/pc1_bins.parquet`.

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
#    see ../../code/opus/bam_fragments.py and the job lists in work/retained/opus/fragments/jobs*.txt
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
