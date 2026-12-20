# Code - Core - Overview

<!-- research/code/core/README.md -->
# Shared measurements and coordinate conventions

The primary Python scripts use [activate.sh](../activate.sh) to resolve roots. The common unit for sequence and signal is a zero-based, half-open interval on mm10. Chromosome names include `chr`. Autosomes 1–19 are the primary analysis set. Original workbooks and reproductions can include other chromosomes. Do not interpret the number of windows as biological replication.

## Inputs and identity

* [The input inventory](../../manifests/inputs.tsv) separates synchronized and shared read-only paths. [Retained products](../../manifests/retained_files.tsv) remain on the instance. [Sample-level inventory](../../manifests/evoc_samples.tsv) preserves the DUET QC CSV columns with file paths added. Every adult and P12 library has independent 5mC and 5hmC **files**. The calls derive from the same assay, with a common denominator.
* [The 194 chromatin signal files](../../manifests/chromatin_tracks.tsv) include tested and supporting marks, pilot and sensitivity files, and a few single reference tracks. Use the `role` field. For example there are 6 adult H2AK119ub tracks per genotype, 5 H3K27ac, 4 H3K27me3, 6 ATAC and 3 Ring1B. The corresponding H2AK119ub, H3K27ac and H3K27me3 early experiments have 4 per genotype, each in two batches. The recombinant GST series has adult and younger data, with the P12 and P13 series kept separate. Scores for H3K4me3 or H3K27me1 single references cannot establish replicate-level genotype differences. The adult CTCF pilot has different preparation labels in the two pairs.
* The H3K36me2 source file with index 21 and S8 says ctrl4. The exact path is assigned to S8mut4 in `/data2/rs_256/workdir/DPA/samplesheets/260221_H3K36me2.csv` and the normalized count table at `workdir/DPA/H3K36me2/260221_H3K36me2_summits/` under that same shared root has S7ctrl4 and S8mut4. Primary comparisons exclude both members of this pair. Replicate numbers alone do not imply that libraries in separate assays came from the same animal.
* [Hashes](../../results/core/reference_identity.tsv) identify several files previously described as merged or used as genotype representatives. The adult H2AK119ub files in the synchronized SDSC directory and shared Hi-C references exactly match numbered control 4 and mutant 2. The shared P12 H3K27ac, H3K27me3 and H2AK119ub pairs match individual libraries of the first batch. All 12 numbered adult H2AK119ub tracks in the plotting directory match the corresponding `_rnorm.bw` file in the normalization directory. A hash mismatch cannot establish that a file is merged. Use multiple libraries for quantitative inference. Original comparisons in the lab's projects may use different inputs.
* CUT&RUN intensity in these tracks is relative. Roman normalization uses a high percentile of peak heights. Differences in background, fragment distribution or dynamic range can remain. We retain the supplied scale for raw signal, compare within-library ratios and ranks where appropriate, and distinguish these from DiffBind estimates from aligned reads. No global abundance claim follows from a change of normalized intensity.

## Site grid and verification

I exported the major chromosome sequences from BSgenome.Mmusculus.UCSC.mm10 version 1.4.3 and verified their lengths, [index and hashes](../../logs/reference.log). I computed the position of the first base of each reference CpG on the plus strand. Each of the [32 fraction tracks](../../results/core/cpg_sources.tsv) had single-base records on that grid. [build_cg.py](build_cg.py) checks all coordinates, ranges and ordering, 5mC/5hmC call support, rounding to thousandths and the upper bound on the sum. Missing observations carry a sentinel that becomes NaN on reading. Zeros represent observed zero signal.

[Of 20,383,623 reference autosomal CpGs](../../results/core/cg_completeness.tsv), 18,698,755 (91.7%) have both fractions in all 16 libraries. Primary cross-stage measurements compare the same positions in every sample. Each CpG receives equal weight within a region. Common coverage can enrich for regions of a particular sequence context. [Panel-specific counts](../../results/core/panel_summary.tsv) count occurrences within each window set and can repeat sites in overlapping windows. For example, the eligible ATAC core set before artifact exclusion has 659,224 common CG occurrences out of 809,178 reference occurrences (81.5%).

The P12 quantification export independently verifies the fractions. In this format, Start is one-based and the fraction denominator is `num_modC + num_C`. The broader `num_total` can include other reads. `num_modC` includes calls whose type was uncertain. [pack_counts.py](pack_counts.py) checks these inequalities, zero coverage and every observed fraction. All eight P12 genome-wide 5mC and 5hmC ratios from counts reproduce the [recorded rates](../../results/core/counts_P12_summary.tsv). Modification totals differ by under 0.000001 percentage points. The [by-chromosome audit](../../results/core/counts_P12_by_chr.tsv) gives maximum site rounding error in fractional units. Pipeline versions (1.6.0 early, 1.5.0 adult) and preparation batches differ across age.

[bin_tracks.py](bin_tracks.py) requires each signal file to cover each autosome continuously in nonoverlapping intervals aligned at 50 bp boundaries, except the terminal partial bin. It expands runs without changing heights, compares six randomly located off-grid windows per chromosome and track to exact pyBigWig statistics, and stores compressed values. The [checks](../../results/core/tracks_qc.tsv) cover 22,116 windows. Some header coverage totals exceed the assembly size. Quantification uses the actual validated intervals. All tracks in this panel passed the coordinate and integral checks. An unrelated WGBS non-CG track issue is documented in [the non-CG investigation](../../investigations/noncg/).

### Regions

[regions.py](regions.py) retains the original peak Fold and FDR with the source row. The laboratory's adult DiffBind full-peak and summit columns use inclusive widths. We subtract one from the start and retain the end to form a BED interval. For a 401 bp window the zero-based center is the inclusive midpoint minus one. Summits that are missing, off-chromosome, outside the corresponding peak, malformed or repeated after validation are omitted from centered analyses. Full-region measurements remain available. Separate legacy reproduction preserves the exact numbers written into the historical BEDs.

The GENCODE vM25 GTF supplies one gene record per identifier and strand-aware TSS. The assay annotation had 20,593 autosomal records matching the GTF by chromosome, symbol, start and an end differing by one base. The GTF is used for new measurements. The vendor BED values are used for historical comparisons. Gene overlap is 1 bp or more. A label of distal refers to distance from annotated gene starts, with explicit CpG exclusions where indicated. It does not establish an enhancer target. TSS distances use gene starts from all gene types, and a separate column uses only protein-coding genes.

The default cleaners flag overlaps with either the three Math1-Cre artifacts in `tads/cre_artifact_blacklist.bed` or `abc/reference/mm10_merged_blacklist.bed`. The scope is the actual peak or gene unless a symmetric extension is explicitly included. [Sources and hashes](../../results/core/region_sources.tsv) cover these masks and annotations. Chromatin states in auxiliary tables are the lab's historical definitions. HOMER PC1 source tracks include three values per genotype at each age. Positive scores correspond to A, as [checked in the contact study](../../investigations/contacts/audit.md). Averaging the three mutant values and subtracting the three controls reproduced each recorded difference within 4 × 10⁻¹⁰.

[measure_all.py](measure_all.py) generated 777,064 region requests, including multiple widths around the same sites, and a separate 1 kb genome grid. Values are exact interval means of the original 50 bp signal with partial bins integrated. The common autosomal CpG totals in the tiles must agree with the [site inventory](../../results/core/cg_completeness.tsv) chromosome by chromosome. Intervals with no measured CpG have explicit missing methylation.

## Re-run the preparation

The workspace root contains the downloaded research directory, synchronized repos and a writable work tree. Edit the environment variables in [activate.sh](../activate.sh), or set them before sourcing. Override LAB_PLOTS, LAB_NORM and LAB_2 when the shared trees move. Keep a separate output root or a clean copy for re-runs. The reference exporter refuses to overwrite a FASTA or index. Files marked as cached by `--resume` require unchanged inputs and code.

```bash
source research/code/activate.sh
mkdir -p "$WORK"/{scratch,cache,reference_data,retained} "$RESEARCH"/results/core
"$MARINER/bin/Rscript" --vanilla research/code/export_reference.R
"$PY" research/code/core/build_cg.py --workers 3
"$PY" research/code/core/track_catalog.py
"$PY" research/code/core/bin_tracks.py --workers 6 --pilot
"$PY" research/code/core/bin_tracks.py --workers 9 --resume
"$PY" research/code/core/track_identity.py
"$PY" research/code/core/regions.py
"$PY" research/code/core/measure_all.py --workers 6
"$PY" research/code/core/pack_wgbs.py
"$PY" research/code/core/pack_counts.py --stage P12 --folder "$REPOS/bigwig/quant_CG"
```

Python 3.12 was provisioned in the dedicated environment. Use [the package versions](../../environments/astra-initial.txt) to reproduce it. The [R package inventory](../../environments/mariner_env-packed/ec2/R-active.tsv) and session information in the reference log describe R. The active mariner package comes from the private prefix and reports 1.9.1. No source repository script is executed with shared output paths.

The [log wrapper](../logrun.sh) records commands, exit codes and hashes of direct implementation arguments. [Logs](../../logs/) include the initial source build failure and successful binary wheels, the unsuccessful process-pool attempt followed by thread dispatch, and the pilot WGBS reference check that first stopped on 0.1004% off-reference records in one chromosome. These failures motivated explicit technical checks. See [WGBS QC](../../results/core/wgbs_qc.tsv) and [all omitted coordinates](../../results/core/wgbs_off_reference.tsv.gz). In the final alignment, calls enter only if the reference has the expected CpG on one strand. A >1% off-reference rate in any chromosome would halt processing. The source coverage tables and expected coordinates were independently inspected.

## Adult exact counts

The [new export](../../investigations/counts/versions.md) matches the late-output QC reports. It differs slightly from the original tracks and the older gene analysis in batch 1. For full counts use the [separate validation and storage procedure](../../investigations/counts/methods.md). For comparisons using both releases, restrict to the 18,698,728 common observations, preserving every affected site in the [audit](../../investigations/counts/results/fraction_mismatch.tsv.gz). I checked the retained integer matrices against the original scratch arrays and verified the source checksums, then [released](../../logs/adult_duplicate_scratch.log) the 152 duplicate arrays in scratch, totaling 3,699,891,640 bytes. Neither the original export nor the retained data was removed.
