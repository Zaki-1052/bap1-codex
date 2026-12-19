# Figure 2: Active cis regulatory loops selectively weaken

*Reorganized 2026-12-06 to match the current layout. The old layout (SE-hub, enrichr GO, mariner-era tables)
is in `../_archive/Figure2_cleanup_2026-12-06/` (archive deleted 2026-12-07) (`MANIFEST.tsv` lists every move).*

**Take-home.** Of 38,053 adult loops (edgeR 3×3), 3,519 weaken (9%) and 4,835 strengthen (13%). Weakened
loops are anchored at active promoters and enhancers, and their change tracks H3K27ac loss. Strengthened loops
carry Polycomb, CTCF and repressed anchors (polycomb–polycomb loops: 54% gained). Differential marks, RNA and
compartments line up with loop direction (panel E).

## Panels

Letters follow the current layout. **No letters are drawn in the exports**; they're added in Illustrator.

| Panel | Built | File stem (`figures/`) | Content | Data (`results/`) | Generator |
|---|---|---|---|---|---|
| A | here | `F2A_loop_volcano` | Differential-loop volcano, adult edgeR 3×3 (FDR < 0.05) | `F2A_loop_volcano.csv` | `stage_fig2_data.py` ← `loops_edger` loop table |
| B | **pending** | — | Loop APAs (control / cKO O/E / log2(cKO/control)), strengthened vs weakened; coolpup.py shift-control O/E (nshifts=10, seed=0) as in Fig 7E/F, 10 kb ICE, span ≥200 kb, n = 3,094 / 2,231; scales shared with S2B | `apa_coolpuppy*/`, `apa_cooltools*/` | `loop_apa_coolpuppy.py`, `loop_apa_cooltools.py`, `loop_apa_replot_shared.py` |
| C | here | `F2C_anchor_type_composition` | Anchor-type composition of up / down / invariant loops (% of anchors); 8-type classifier revised 2026-12-19 — Bivalent_Promoter (K4me3+K27me3 ≤2 kb TSS) re-instated before Repressed_Promoter (now no K4me3); Polycomb excludes K27ac | `F2C_anchor_type_composition.csv` | `loops_edger/scripts/fig2C_anchor_composition.py` (copied in by `stage_fig2_data.py`) |
| D | here | `F2D_k27ac_loop_scatter` | Loop log₂FC (edgeR 3×3) vs ΔH3K27ac (DiffBind fullpeak Fold) at K27ac anchor bins; decile median + IQR. ρ = 0.294, n = 27,915 | `F2K_k27ac_contact_bins.csv` | `k27ac_contact_scatter.py` |
| E | **local** (reference render here) | `F2E_overlap_enrichment` | Enrichment of RNA / ATAC / mark sets and compartments at loops up / down / invariant | `F2E_overlap_enrichment.csv` (+ `panelE_overlap/`) | `stage_fig2_data.py` (stages overlap-project runs) |
| F | here | `F2F_loop_fate_by_class` | Loop fate (lost / invariant / gained) by paired anchor class | `F2F_loop_fate_by_class.csv` | `loops_edger/scripts/fig2F_loop_fate.py` |
| G | **local** | — | chr9:90.5–92.5 Mb (Zic4 / Zic1) control / cKO map + H2Aub, H3K27me3, H3K27ac tracks | — | built locally |

Build: `Figure2_compute.ipynb` → `Figure2_plot.ipynb` (reads `results/` only). Kernel = `cooltools` env.

> **`figures/F2C_loop_APA.*` is the in-progress panel-B APA render**, kept under its old name while the coolpup
> redo runs. It is *not* panel C. Everything APA (`scripts/loop_apa_*`, `genova_loop_apa*.R`, `plot_apa_P13.py`,
> `results/apa*/`) was left untouched in this reorg.

### Things to check in the layout
- **D was repointed to the edgeR 3×3 loops on 2026-12-06.** Your layout's ρ = 0.256 / n = 28,616 came from the
  older mariner loop table. Update the stats box to **ρ = 0.294, p < 10⁻³⁰⁰, n = 27,915** (K27ac anchor bins with an
  overlapping DiffBind peak, from 20,871 loops with a K27ac anchor). The old tables and render are in
  `../_archive/Figure2_cleanup_2026-12-06/panelD_mariner_pre3x3/` (archive deleted 2026-12-07). The script's two QC renders (WT-K27ac-level
  version: ρ = −0.11 bigwig / −0.09 DiffBind) now go to `results/qc_renders/`, not `figures/`.
- **E:** 42 cells, 4 n.s. (pink): RNA up × loops down, RNA up × loops invariant, RNA down × loops up, H3K27ac down × loops up.
  H3K27ac down × loops up has log₂OR −1.55 but sits at the spatial null (z = −1.2): colour is log₂OR, significance is the permutation padj.

## Loop calls (A, C, D, F; and the loop beds in E)

edgeR 3×3 adult, from `/data2/rs_256/hic/cool/edger_differential/loops_edger`: RAW observed counts (`04_extract_native.R`,
`pullHicMatrices norm="NONE"`, each loop at its native 5/10/25 kb resolution) → central 3×3 sum → per resolution:
`filterByExpr`, `keep.lib.sizes=FALSE` (library size = colSums over retained loops), **TMM** (`calcNormFactors`),
robust `estimateDisp` + `glmQLFit`/`glmQLFTest` (`10_build_loop_table.R`) → merged. **No loess offsets** (loess was
only ever a side check; those scripts were deleted 2026-12-19). 39,344 merged HiCCUPS loops → 1,285 dropped by
autosome + Cre-artifact + 250123-blacklist filter → 6 by `filterByExpr` → **38,053 tested**. P13 extraction =
`08_extract_p13.R` (38,854 tested). Direction: `up_in_mutant` = strengthened, `down_in_mutant` = weakened,
`non_significant` = invariant (FDR ≥ 0.05). Copies of the pipeline and panel scripts are in `scripts/edger3x3/`.
They're for provenance only, so re-run them in `loops_edger`.

`results/loops_{gained,lost}.bedpe` are byte-identical copies of `loops_edger/results/apa/loops_{gained,lost}_adult_3x3.bedpe`.

## Panel E: where the tests come from

The tests are run in the overlap project (`/data2/rs_256/workdir/overlap/runs/`), not here.

| Block | Source run | Engine | Universe |
|---|---|---|---|
| ATAC / H3K27ac / H3K27me3 / H2Aub up & down × loops | `261101_HM_in_loops/spatial_fullpeak` | spatial `randomizeRegions`, count.once, 1e4 perms (`regioneReloaded.R`) | pooled 4-mark HM consensus footprint (181.5 Mb) |
| RNA up / down × loops | `261101_HM_in_loops/DEG_in_loops` | hypergeometric label-shuffle, 1e6 (`label_shuffle.R`) | all 14,695 tested genes |
| A / B / PC1 up / PC1 down × loops | `261026_loops_diffhic3x3/Fig1_loop_in_cmpt` | label-shuffle, 1e6 | all loop anchors. Query = loop set, displayed transposed |

- Colour = log₂ odds ratio (clipped ±3). Dot area = % of the query set in the region. For the compartment block that's
  the % of the loop set's anchors in the compartment.
- Marks are capped fullpeak (summit-anchored 10 kb cap; ATAC uncapped). The 400 bp summit sensitivity run is staged in
  `panelE_overlap/HM_in_loops_summit_combined.csv` (z r = 1.000 vs fullpeak).
- Loop, compartment, mark and DEG beds all include chr1/chr2. Only the TAD beds had the chr1/chr2 bug fixed in
  `261206_TAD_chr1chr2_fix`, and Fig 2 has no TAD sets.
- Copies of the run scripts and engines are in `scripts/panelE_overlap/`.

## Files other figures read (don't move or rename)

| File | Read by |
|---|---|
| `results/mariner_universe/full_universe_annotated.tsv` | Fig 3 `insulation_lost_enh_prom.py`, `_diffbind_fullpeak_validation/` (panel D no longer reads it) |
| `results/mariner_universe/merged_all_results.tsv` | Fig 5 `change_vs_change.py` |
| `results/loops_{gained,lost}.bedpe` | Fig 3 `pg_pitx2_triangle.R`, Fig 4 `p13_hicview/{run_long2short_p13,pair_loops_render}.R` |

`mariner_universe/` is written by `scripts/annotate_full_universe.R`.

### Supplementary generators
- **Supp Fig S3 GO butterflies moved out (2026-12-08):** `go_clusterprofiler{,_CC}.R` now live in `../../Supplementary/S3_loop_GO_span/scripts/` as `go_bp.R` / `go_cc.R`, writing their panels + term tables directly into that figure's own `panels/` (they were never Fig 2 panels). Promoter-anchor GO variant still comes from `loops_edger/scripts/fig2GO_promoter.R`.
- `render_s2_loop_lengths.py`: main Fig 2D (`F2D_loop_span_3dir` → `figures/`) **and** the exploratory Supp Fig 3 loop-span extras (class-pair / remaining-class violins + `S3_loop_span_stats.csv` → `../../Supplementary/S3_loop_GO_span/panels/`). It stays here because it also renders main Fig 2D; the Supp Fig S3 panel-C span table is instead built in-directory by `S3_loop_GO_span/scripts/build_loop_span_byclass.py`. `loop_span_byclass.py`: Fig 2 by-class span (`F2_loop_span_*byclass*` → `figures/`/`results/`).
- `genova_loop_apa_P13.R`, `plot_apa_P13.py`: P13 APA for S2. S2's README marks `plot_apa_P13.py` as superseded; it's left untouched with the rest of the APA work.

## Reproduce (inputs · environment · run order)

**Environment.** Notebook kernel = `cooltools` conda env; coolpup APAs use `coolpup.py`/coolpuppy in the same env; GO + loop annotation use R (`clusterProfiler`, `edgeR`, `GenomicRanges`).

**Inputs:**
- Hi-C: adult `/data2/rs_256/hic/cool/{ctrl,mut}_merged.mcool`; P13 `/data2/rs_256/hic/cool/P13/{ctrl,mut}_merged.mcool`
- edgeR 3×3 loop calls: `/data2/rs_256/hic/cool/edger_differential/loops_edger/results/edger_3x3_loops_adult_annotated.tsv` and `.../results/apa/loops_{gained,lost}_adult_3x3.bedpe`; universe `.../mariner_hi-c/loops/outputs/250402-late_outputs/bedpe_final/merged_all_loops_nonredundant.bedpe`
- Marks: `/data2/rs_256/hic/ref_bigwigs/H3K27acCtrl.bw`; DiffBind `/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/fullpeak_diffbind/adult_H3K27ac_annotated.xlsx`
- GENOVA: `/data2/rs_256/hic/GENOVA/hic/{P12_explist.RData,adult_explist.10000.RData}`
- Masks: `/data2/rs_256/workdir/Func_annotation_v2/{250123blacklist.bed,mm10_permutation_mask.bed}`

**Run order:** `scripts/stage_fig2_data.py` (+ `annotate_full_universe.R`, `loop_apa_coolpuppy.py`→`loop_apa_replot_shared.py`, `loop_span_byclass.py`, `render_s2_loop_lengths.py`) → `results/` → `Figure2_plot.ipynb`. (Supp Fig S3 GO = `../../Supplementary/S3_loop_GO_span/scripts/go_{bp,cc}.R`.) Loop-in-compartment/mark permutation: `../../workdir/overlap/runs/261101_HM_in_loops`.

**Key params:** APA coolpuppy (nshifts), 10/25 kb; edgeR 3×3; loop classes by anchor annotation.
