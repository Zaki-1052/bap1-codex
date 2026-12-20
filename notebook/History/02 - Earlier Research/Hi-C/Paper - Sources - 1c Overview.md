# Figure 1: Bap1 loss remodels compartments and TADs in step with chromatin state

*Reorganized 2026-12-05 to match the current layout. The old B–G layout and its leftovers are in
`../_archive/Figure1_cleanup_2026-12-05/` (archive deleted 2026-12-07) (`MANIFEST.tsv` lists every move).*

**Take-home.** Global A/B organization is preserved (PC1 r = 0.985; 4.1% of bins switch sign).
The changes that do occur in compartments (ΔPC1) and TADs (inclusion ratio) line up with chromatin-state
changes: active/accessible gains go A-ward, and repressive gains or active losses sit in weakened TADs.

## Panels

Panel letters follow the current layout. **No letters are drawn in the exports**; they're added
in Illustrator, along with the final formatting (italic *Bap1*, etc.).

| Panel | Built | File stem (`figures/`) | Content | Data (`results/`) | Generator |
|---|---|---|---|---|---|
| A | **local** | — | Design schematic: Bap1 cKO (Bap1 f/f; Math1-cre), P13 + adult; Hi-C, CUT&RUN, RNA-seq, ATAC-seq | — | drawn |
| B | here | `F1B_pc1_ctrl_vs_cko` | PC1 control vs cKO, adult 25 kb; switches = PC1 sign flip | `compartment_switch_differential_adult_25kb.csv` | upstream `mark_saddle/dev_comparison/scripts/compartment_switch_differential.py 25` → loaded by `scripts/pc1_diff_loader.py` |
| C | here | `F1C_overlap_enrichment` | Enrichment of differential sets (marks, ATAC, RNA, TADs) in TAD / compartment / PC1-change regions | `F1C_overlap_enrichment.csv` (+ `panelC_overlap/`) | `scripts/build_panelC_table.py` (stages overlap-project runs) |
| D | here | `F1D_tad_inclusion_volcano` | TAD inclusion-ratio volcano, n = 4,709 (up 955 / down 182 / invariant 3,572) | `f1_tad_pc1.csv` | `scripts/fig1_compartment_tad.py` |
| E | **local** | — | chr1:111.5–117.5 Mb control / cKO / difference + ΔPC1 + Δinsulation | `bedgraphs/` tracks | `scripts/insulation_merged.py`, `scripts/make_bedgraphs.py` |
| F | **local** | — | chr10:108–110 Mb, same layout as E | `bedgraphs/` tracks | same as E |

Build: `Figure1_compute.ipynb` (`scripts/` → `results/`, heavy) → `Figure1_plot.ipynb` (reads
`results/` only, writes editable PNG/PDF/SVG to `figures/`). Kernel = `cooltools` env.

### Numbers to check in the layout
- **B:** the layout says **R² = 0.98**, but the data gives **r = 0.985, R² = 0.971**. The export prints
  `R² = 0.97`. Use that, or relabel as r = 0.98.
- **C:** 68 cells, 66 significant. The two n.s. cells (pink) are H2Aub down × PC1 up and RNA down × B compartment.

## Panel C: where the tests come from

The tests are run in the overlap project (`/data2/rs_256/workdir/overlap/`), not here. Engine:
hypergeometric **label-shuffle** (`label_shuffle.R`, `rhyper`, 1e6 draws). It's valid because each query is a
subset of its universe.

| Block | Source run | Query | Universe |
|---|---|---|---|
| top 10 × 6 | `runs/261206_TAD_chr1chr2_fix/HM_in_TAD_cmpt_fullpeak` (headline) | K27ac / K27me3 / H2AK119ub / ATAC up & down (10 kb summit-anchored cap; ATAC uncapped), adult DEGs up & down | the mark's adult consensus peaks; DEGs: all 14,695 tested genes |
| bottom 2 × 4 | `runs/261206_TAD_chr1chr2_fix/TAD_in_cmpt` | TAD up / down | all 4,709 TADs (up ∪ down ∪ invariant, un-merged) |

- Colour = log₂ odds ratio (clipped ±3). Dot area = % of the query set in the region (`observed / n_query`).
  Pink = padj ≥ 0.05.
- **TADs are the panel-D calls:** up 955 / down 182 / invariant 3,572, chr1–19, whole domains. The run
  `261206_TAD_chr1chr2_fix` (2026-12-06) replaced the earlier sources (`261101_HM_in_TAD_cmpt`,
  `260720/Fig1_TAD_in_cmpt`). Their TAD beds were missing chr1/chr2, and their `TAD_all` was wrongly merged.
  Signs and the two n.s. cells didn't change, but magnitudes did (e.g. TAD up × PC1 up went from +2.67 to +2.35).
  The old staging is in `../_archive/Figure1_cleanup_2026-12-05/superseded_panelC_pre261206/` (archive deleted 2026-12-07).
- A 400 bp summit sensitivity run is staged too (`panelC_overlap/HM_in_TAD_cmpt_summit_*`).
- Exact copies of the run scripts, for provenance only (they use absolute paths into the overlap tree),
  are in `scripts/panelC_overlap/`: `label_shuffle.R`, `run_261206.R`, `stage_tads.py`. The source README is
  `results/panelC_overlap/SOURCE_README_261206_TAD_chr1chr2_fix.md`.

## Files other figures read (don't move or rename)

| File | Read by |
|---|---|
| `results/compartment_switch_differential_{adult,P13}_25kb.csv` | Supp S1 (`pc1_volcano_switch.py`, `switch_differential_25kb_markpeak.py`), Fig 5 (`f5_transaffinity_markpeak.py`, `transaffinity_vs_dmark_corr.py`), Fig 6 (`fig6_affinity_anchordef.py`) |
| `scripts/pc1_diff_loader.py` | Supp S1 PC1 panels (and panel B) |
| `scripts/artifact_mask.py` | Fig 5 scripts, `insulation_merged.py`, `make_bedgraphs.py`, `pc1_diff_loader.py` |
| `results/LIVE_tad_inclusion_volcano.csv` | `Supplementary/S1_.../go_tad_butterfly.R` (S1 GO panels) |

### Supplementary generators that still live here
These aren't Fig 1 panels. Move them when their supplement is reorganized:
- `scripts/switch_differential_25kb_markpeak.py`: writes S1 `compartment_switch_differential_25kb_<mark>`. It no longer
  writes a copy into `figures/` here.
- `scripts/nar_fig1_replicate.py` (+ `results/nar_fig1_replicate.{csv,json}`): NAR-2024 replicate metrics
  (scaling, DLR, cis/trans, compartment strength). Its figures go to `mark_saddle/.../nar_figures` and feed **S8** (`nar_fig1H_DLR`).
- `go_tad_butterfly.R` moved to `Supplementary/S1_data_quality_compartments/` on 2026-12-05 and now writes the `S1_GO_TAD_*` stems directly.

## Track data for E/F (`results/bedgraphs/`, `make_bedgraphs.py`)

4-column bedGraphs (no header, sorted, NaN bins dropped), for the locally built E/F panels.

| File | Content |
|---|---|
| `PC1_{ctrl,mut,delta}_adult_25kb.bedgraph` | canonical HOMER PC1, mean of 3 animals per genotype; + = A |
| **`INS_{ctrl,mut,delta}_10kb_w{100,200,500}kb.bedgraph`** | log₂ insulation; **the working set for plots** (E/F use the 10 kb / 200 kb track) — **kept** |
| `BOUNDARIES_{ctrl,mut}_<grid>kb_w<W>kb.bed` | Li-thresholded boundary calls; score = boundary strength |
| `artifact_mask_regions.bed` | the 3 line-artifact intervals, to grey out on a plot |

*Cleanup 2026-12-07: the unused 25 kb-grid INS tracks (`INS_*_25kb_w*`), the intermediate `insulation_merged_{10,25}kb.csv`, and the unused `compartment_switch_differential_P13_25kb.csv` were deleted (~133 MB; regenerable via `insulation_merged.py` / `make_bedgraphs.py`). Kept: the 10 kb INS working set, PC1 tracks, boundary calls, and the live `compartment_switch_differential_adult_25kb.csv` (read by `Figure1_plot.ipynb`).*

- `delta = mut − ctrl` for both signals. Single-genotype tracks keep the artifact bins, because the artifact
  hits both genotypes. The **delta** tracks drop the 529 artifact bins, because there the artifact would
  look like a genotype effect.
- PC1 only exists at 25 kb, and insulation is plotted at 10 kb. Draw them as adjacent tracks; never join
  them on coordinates. For any bin-wise PC1-vs-insulation analysis, use the 25 kb insulation set.

### Bin-level insulation tables (`insulation_merged.py`)
`insulation_merged_{10,25}kb.csv` come from the merged KR-balanced coolers. They're wide over windows:
`ins_{ctrl,mut}_w<W>kb`, `dins_w<W>kb`, `bs_*` (boundary strength), `is_boundary_*`, and `artifact_masked`
(flagged, not dropped). Grid (10 / 25 kb) ≠ window (`w<W>kb`). Insulation is near-identical genome-wide
(r ≈ 0.98, mean |Δins| 0.06–0.08): the changes live in the tails. 25 kb reads the coarsened
`mark_saddle/adult/data/coolers/{ctrl,mut}_25kb.cool`; the script asserts their contact sums equal the merged
mcools' (ctrl 1,464,074,450 / mut 1,359,503,593). A 25 kb *window* isn't computable (it's sub-bin or not a
whole multiple of the bin size). That's settled and not pursued.

## Reproduce (inputs · environment · run order)

**Environment.** Notebook kernel = `cooltools` conda env (`/home/ubuntu/miniconda3/envs/cooltools/bin/python`); overlap/permutation helpers use R (`GenomicRanges`).

**Inputs (absolute paths the scripts read):**
- Hi-C (adult, KR-balanced): `/data2/rs_256/hic/cool/ctrl_merged.mcool`, `/data2/rs_256/hic/cool/mut_merged.mcool`
- TADs: `/data2/rs_256/hic/TADs/TAD_master_autosomes.tsv`, `/data2/rs_256/hic/TADs/TAD_signal_modifications.tsv`
- Loops/marks: `/data2/rs_256/hic/master_annotated_loops.tsv`
- Mask: `/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed` (+ Cre-artifact mask via `artifact_mask.py`)
- Panel C TAD enrichment permutation: `../../workdir/overlap/runs/261206_TAD_chr1chr2_fix` (label-shuffle hypergeometric; earlier TAD beds lacked chr1/chr2 — use this run).

**Run order:** `scripts/stage_fig1_data.py`/`fig1_compartment_tad.py`,`insulation_merged.py`,`switch_differential_25kb_markpeak.py`,`pc1_diff_loader.py` (+`panelC_overlap/`, `nar_fig1_replicate.py`) → `results/` → `Figure1_plot.ipynb` (reads `results/` only, letter-free exports via `figstyle.save`).

**Key params:** compartments/PC1 @ 100 kb; insulation/switch @ 25 kb; superscript-minus = U+02D7; no panel letters in exports.
