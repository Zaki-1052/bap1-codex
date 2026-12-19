<!-- investigations/nuclear/reproduction.md -->
# Reproducing the external perturbation and developmental comparisons

Use the common [environment and preparation](../../code/core/README.md) from the workspace root and a separate output tree. Run the [Frank](../development/methods.md), [atlas and distance](../lineage/methods.md), [ATAC](../fragments/README.md), [H2A.Z identity](../variant/README.md) and [contact input checks](../contacts/reproduce.sh) first. Set LAB_2 to the shared root containing hic and workdir and REPOS to the synchronized directory. The installed hictk v2.2.0 is invoked with conda run --prefix for .hic conversion and re-binning. Set HICTK_PREFIX and CONDA_EXE if the shared installation is elsewhere. A hictkpy wheel attempt [failed](../../logs/hictkpy_install.log) because the host has glibc 2.27 and that release's Linux wheels require 2.28. The installed CLI supplies all the needed functions. I also tried the laboratory cooler CLI, which cannot create its multiprocessing lock here. The direct HDF5 calculations are verified by conservation of pixel totals, marginal totals, symmetry and independent reconstruction of published measurements.

The [source retrieval steps](README.md) must precede the commands below. Only the source workbooks and selected public genomic profiles are used in this stage. Hi-C files remain in the scratch area until their verified 25 kb equivalents are confirmed. External source IDs, URLs, metadata and file hashes are in the linked tables.

### Public regions, independent normal activity and perturbations

```bash
source research/code/activate.sh
n=research/investigations/nuclear
"$PY" "$n/run_inventory.py"
"$PY" "$n/panels.py"
"$PY" "$n/intervals.py" all
"$PY" "$n/phenotypes.py"
"$PY" "$n/trajectory.py"
"$PY" "$n/timing_strength.py"
"$PY" "$n/crossing.py"
"$PY" "$n/timing_absolute.py"
"$PY" "$n/timing_figure.py"
"$PY" "$n/absolute_figure.py"
```

[Source IDs](../../logs/nuclear_panel_ids.log) · [ENA and GEO links](../../logs/public_nuclear_runs.log) · [Measurement](../../logs/nuclear_loci.log) · [Extracted source checks](results/public_signal_checks.tsv) · [Site effects](../../logs/nuclear_phenotypes.log) · [Trajectory](../../logs/nuclear_time_groups.log) · [Activity](../../logs/nuclear_strength.log) · [Balanced tests](../../logs/nuclear_matched_timing.log) · [Absolute levels](../../logs/nuclear_absolute.log) · [Timing plot](../../logs/nuclear_timing_plot.log) · [Trajectories plot](../../logs/nuclear_trajectory_means.log).

I checked the printed source headers, intervals and reported logFC signs against their original signal columns. Tables extending across multiple groups are split by column and numbered with the original spreadsheet row. The estimated Etv1 labels use an explicit one-to-one score match checked on the source maps. The extracted measurements use the same 50 bp exact integration and common-site CG code as the other investigations. I checked the six public files for gaps, interval order, bin alignment, chromosome length, exact pyBigWig means and nonnegative values. The visual summaries use log₂(signal + offset) where stated, plus an offset-free analysis on the ratio of means. An initial [reserved pandas name error](../../logs/nuclear_time.log) preceded the corrected quantile selection. A [naming collision](../../logs/nuclear_midpoint.log) in the support-table code preceded the complete endpoint comparison. I inspected both final PDFs.

### Physical contacts

```bash
source research/code/activate.sh
n=research/investigations/nuclear
"$PY" "$n/maps.py" d8_ctrl_m6 d8_etv1KD d14_ctrl_NovaXP_setA d14_etv1KD_NovaXP_setA
"$PY" "$n/network.py" public_unmasked
"$PY" "$n/validate_reference.py"
"$PY" "$n/contact_effects.py" public_unmasked
"$PY" "$n/network.py" lab100
"$PY" "$n/contact_effects.py" lab100
"$PY" "$n/network_figure.py" lab100
```

The [initial map transfer](../../logs/external_hic_first.log) and [resumed public map](../../logs/external_hic_d14_resume.log) use curl range resumption. The last file stopped with curl 18 and 1,042,697,792 bytes outstanding. The resumed transfer matched the server length, passed the .hic validation, converted and passed Cooler index and pixel validation. Every map has per-accession source and cooler JSON metadata in results. [Public scores](../../logs/nuclear_perturbation_network.log) · [Published direction check](../../logs/nuclear_validate_reference.log) · [Public calculation](../../logs/contact_effects_public_unmasked.log) · [Lab trial](../../logs/nuclear_hub_trial.log) · [All lab libraries](../../logs/nuclear_hub_full.log) · [Effects](../../logs/contact_effects_lab100.log) · [Plot](../../logs/nuclear_network_plot.log). The 100 kb figure was inspected after rendering.

### Additional maps and raw ChIP data

I coarsened the 5 kb original files to 25 kb, with common ICE normalization settings for all 12 libraries. The [pilot](../../logs/nuclear_lab25_pilot.log) used `--pilot`. The remaining samples were divided between the [first group](../../logs/lab25_pairsA_status.tsv) and [second group](../../logs/lab25_pairsB.log). From a clean location, running `"$PY" "$n/lab25.py"` will process all in one call. After the individual files are verified, the same command can combine and verify the completion records. Only once that step succeeds, run network.py, contact_effects.py and network_figure.py with the argument `lab25`. These commands describe the procedure. Consult the latest [status](../../STATUS.md) to see which were run.

The earlier Frank data are a separate check. I also started a direct analysis of the four normal public H3K27ac single-end runs from [GSE60731](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60731), using the lab mm10 reference rather than lifting peak calls from mm9. Set MM10_INDEX to the Bowtie 2 prefix. It requires an existing reference index. No input is modified. [Build](../../logs/nuclear_single_build.log) · [Initial alignment log](../../logs/nuclear_healthy_reads.log).

```bash
mkdir -p "$WORK/retained/nuclear/single" "$WORK/scratch/nuclear"
g++ -std=c++17 -O3 -Wall -Wextra -I"$MARINER/include" "$n/single.cpp" -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lhts -o "$WORK/retained/nuclear/single/single"
"$PY" "$n/single.py" --threads 3
```

### Storage and alignment revisions

The [first four scratch .hic files](../../logs/nuclear_scratch.log) were released after reconfirming their checksums, on-disk sizes, source IDs and the four 25 kb products with [a restricted verification script](../../code/review/verified_map_scratch.py). The 12,623,738,736 bytes can be retrieved from the same sources. The converted maps remain. The first Frank transfer ended early at 738,311,746 of 910,393,380 bytes. Curl reported error 56 followed by status 0 after automatic retry. The length and digest checks in the script stopped the workflow. The [revised script](single.py) uses verified byte ranges. The [new log](../../logs/nuclear_healthy_ranges.log) confirms the completed file matched the archive MD5 before alignment. No result used a truncated file.

### Finer resolution and independent aggregate checks

```bash
source research/code/activate.sh
n=research/investigations/nuclear
"$PY" "$n/lab25.py"
"$PY" "$n/network.py" lab25
"$PY" "$n/contact_effects.py" lab25
"$PY" "$n/network_figure.py" lab25
"$PY" "$n/maps.py" d8_brd4KD d8_top1-2bKD d14_brd4KD_NovaXP_setB
"$PY" "$n/extra_network.py" public_extended
"$PY" "$n/extra_network.py" public_common
"$PY" "$n/public_cross.py"
```

[Completed 12-map check](../../logs/lab25_verified_all.log) · [Network](../../logs/lab25_network.log) · [Effects](../../logs/lab25_effects.log) · [Figure](../../logs/lab25_figure.log) · [Additional sources](../../logs/nuclear_other_maps.log) · [Last 493,311,694 bytes resumed](../../logs/nuclear_brd4_resume.log) · [Individual masks](../../logs/extra_network_individual.log) · [One common mask](../../logs/extra_network_common.log) · [Final source comparisons](../../logs/trans_seven_by_day.log).

The first [supplement check](../../logs/trans_seven.log) stopped when the Etv1-gain panel had no day-8 values. The final check asserts their absence and makes no day-8 comparison to that panel. The maps can be analyzed for other targets regardless of which panels supplied original scores. For the additional public maps only their [verified scratch downloads](../../logs/extra_map_scratch.log) were released. The converted files and per-file hashes are retained. I inspected the rendered 25 kb figure.

## Reorganized Hi-C directories

The 171-region source in [the execution manifest](results/panel_inputs.tsv) moved during this investigation. [panels.py](panels.py) now uses the results folder inside `hic/cool/exploratory/megaenhancer_report/` under LAB_2. The original invocation used `hic/cool/megaenhancer_report/results`. Set MEGAENHANCER_RESULTS explicitly for a separate tree. The digest must match the original BED. To check against the archived numerical results, run `"$PY" -u research/reviews/final/panel_paths.py` from the same activated workspace. This reprocessing used all five identical inputs and recovered 15/15 uncompressed outputs byte for byte in private scratch, including all region, transcript and overlap tables. [Check](../../reviews/final/panel_checks.tsv) · [Execution](../../logs/panel_source_replay.log).
