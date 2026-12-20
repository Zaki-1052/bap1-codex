# Memory - Fullpeaks

<!-- memory/fullpeaks.md -->
# Prefer full-width peaks for regional comparisons

**Zara's preference is to use full peaks by default.** See [her instruction](communications.md#default-peak-geometry) in the primary research thread. This applies to new regional overlaps and quantification. Retain the historical unit for reproduction. Centered signal, local gradients or focal peak questions can use another geometry with the reason stated. Keep the original anchor/contact units in Hi-C.

## Where to find the intervals

* `repos/early-modality/data/fullpeak/` contains all 12 H3K27ac and H3K27me3 files, three labels per mark and age. The adult stems are `K27ac_fullpeak_` and `K27me3_fullpeak_`. The P12 stems are `P12_H3K27ac_fullpeak_` and `P12_H3K27me3_fullpeak_`. Suffixes are `up.bed`, `down.bed`, `invariant.bed`. The latter denotes a result below the differential threshold. See `repos/early-modality/viz_sections/_shared_config.R` lines 160–178. The lab config explicitly recommends these files for overlaps.
* `repos/early-modality/data/PI/adult/K119ub_fullpeak_*.bed` supplies all three adult H2AK119ub classes for the manuscript analyses. **The separate `PI/p12/P12_H2AK119ub_*.bed` files in this project are summit windows.** For P12 H2AK119ub full peaks use the P12 DPA files and the full-peak workbook below. Keep the historical developmental-control peak files separate.
* In the read-only `/data2/rs_256/hic/cool/paper/reference/`, use `peaks/consensus/{adult,P12}_DPA/fullpeak_summits/` and `diffbind/fullpeak_diffbind/`. The former contains **both** shapes, and often just up/down calls. Use `*_fullpeak_*` for full peaks. The matching workbook's Output sheet supplies the full row population and below-cutoff class. Use `Peak_Chr`, `Peak_Start`, `Peak_End`. The earlier columns `seqnames`, `start`, `end` give summit annotations, including some merged-width intervals. Do not use the separate H2AK119ub v3 calls for this figure. These workbook files can report Excel dimension A1. Reset that metadata on a read-only stream as in [the reader](../paper/read_sources.py).
* In the complete adult DiffBind text exports under `repos/mariner_hi-c/peaks/diffbind/` there are also 212 autosomal tests without a matched summit across the four assays. Eight pass the differential cutoff. These rows are absent from the annotated workbook sets. Use all tested rows when targeting the original entire test population. Use the workbook set for direct comparison to the downloaded BEDs. The [source crosswalk](../paper/evidence/workbooks.tsv) and [differences](../paper/evidence/membership_differences.tsv) distinguish them.

## Conversion and verification

All 97,286 autosomal rows in the 12 downloaded BEDs match the corresponding full-width Output rows and direction **as written**, with one-based inclusive DiffBind endpoints. To make conventional mm10 BED, subtract one from the left coordinate only. Do not apply this correction to arbitrary other BED files or to the converted files. The original peak width is end − start + 1. The H2AK119ub check in [the coordinate audit](../reviews/final/coordinates/README.md) is separate from the restored GENCODE gene end.

The [new BED4 copies](../paper/fullpeaks/) use zero-based starts and exclusive ends with the fourth field `up`, `down` or `below_cutoff`. They are autosomal before the study mask and have their original widths. [Every file and comparison](../paper/fullpeaks/bed_sources.tsv) · [All seven workbook sets](../paper/fullpeaks/sources.tsv) · [Width and mask counts](../paper/fullpeaks/widths.tsv) · [Code](../paper/fullpeaks.py) · [Execution](../logs/paper_fullpeaks.log).

The historical Hi-C label `spatial_fullpeak` includes a 10 kb cap. The paper workbook comparison using uncapped peaks preserves all 96 revised effect signs across 1C, 2E and S1F. [Same peak source with and without the cap](../paper/fullpeaks/compared_with_cap.tsv). Peak widths can matter in other analyses, especially when the historical alternative uses short summit windows or when the question concerns how much signal extends outside the summit. See [fixed developmental intervals](../reviews/final/histone/README.md).
