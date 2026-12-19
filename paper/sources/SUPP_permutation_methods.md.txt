# Supplementary — permutation / co-localization methods

Restricted to the permutations shown in the final panels: **adult** differential features in
TADs/compartments and in loops, and **developmental** (P12) features in **P13** compartments.
Machine-readable copy: `SUPP_permutation_universes.csv` (same folder).

## Shared conventions
- **Inputs.** Capped-fullpeak primary (SEACR peaks winsorized to a summit-anchored **10 kb cap**;
  ATAC uncapped) + a **400 bp summit** sensitivity track; concordant throughout. Autosomes only;
  250123 blacklist + mm10 gaps + chr6/8 artifact mask applied on load. Overlaps use
  **`count.once = TRUE`** (a broad peak counts once).
- **Effect size vs significance.** Heatmaps are **colored by log2 odds ratio** (contingency OR
  vs the universe/footprint) but **starred by the permutation padj** (BH). log2OR is width-
  sensitive and unreliable near zero; direction/significance come from the permutation.
- **Engine rule.** **Label-shuffle** (hypergeometric relabel, `rhyper`, 1e6) is used wherever the
  query is a subset of a closed universe — a mark's differential peaks ⊆ its own consensus; DEGs
  ⊆ all tested genes (`DEG_all`); differential TADs/loops ⊆ `TAD_all`/`loops_all`. **Spatial
  randomize** (`regioneR::randomizeRegions`, 1e4) is used only for **HM/ATAC in loops**, where the
  query is placed at random positions within the pooled HM footprint (no closed relabel set).
  For that spatial run the null is generated with `regioneR::randomizeRegions`, but overlaps and
  the two-sided empirical p = `(2·min(#≥obs, #≤obs)+1)/(ntimes+1)` are computed inline (not via
  `regioneR::permTest`) so that **one randomization is reused across the three loop targets** and
  the run is checkpointed/resumable; this is the same (ntimes+1)-smoothed permutation estimator
  permTest uses. The earlier `261026/Fig1_HM_in_loops` used `permTest` directly.
- **TADs (2026-12 correction).** All differential-TAD beds were re-staged from the paper's
  Fig1 **LIVE inclusion volcano** (`Figure1_domain_remodeling/results/LIVE_tad_inclusion_volcano.csv`),
  n=4,709 (up=955, down=182, invariant=3,572; padj<0.05 & |ΔIR|≥0.1), **chr1–chr19**. Each
  TAD's region is the **whole domain** (not an anchor). TAD beds are loaded **unmasked** so a
  large domain that merely clips a gap/blacklist sliver is not dropped wholesale (default
  masking removed 226/4,709, slightly category-biased); this is safe because the sets TADs
  pair with are themselves masked. The prior TAD beds were chr1/chr2-deficient (chr3–19 only)
  and used a wrongly-merged TAD_all — all TAD panels here were recomputed.
- **"P13 HM" = P12 DiffBind peaks.** There is no P13 CUT&RUN assay; the developmental panel pairs
  P12 differential features with P13 compartments. P13 has no significant differential TADs, and
  there is no P12 ATAC — hence compartments only, and no ATAC row, in the developmental panel.

## Adult — differential features in TADs & compartments
| query | targets | engine | universe (n) | ntimes | run |
|---|---|---|---|---|---|
| H3K27ac up/down | TADs {up,down,inv} + {A,B,PC1↑,PC1↓} | label-shuffle | H3K27ac consensus (25,552) | 1e6 | `261206_TAD_chr1chr2_fix` |
| H3K27me3 up/down | " | label-shuffle | H3K27me3 consensus (18,352) | 1e6 | " |
| H2AK119ub up/down | " | label-shuffle | H2AK119ub consensus (39,161) | 1e6 | " |
| ATAC up/down | " | label-shuffle | ATAC consensus (46,987) | 1e6 | " |
| DEG up/down | " | label-shuffle | DEG_all (14,695) | 1e6 | " |
| TADs up/down/inv | {A,B,PC1↑,PC1↓} | label-shuffle | TAD_all (4,709) | 1e6 | `261206…/TAD_in_cmpt` |

## Adult — differential features in loops (diffHic 3×3)
| query | targets | engine | universe / footprint | ntimes | run |
|---|---|---|---|---|---|
| H3K27ac, H3K27me3, H2AK119ub, ATAC up/down | loops {up,down,inv} | **spatial randomize** (count.once) | pooled 4-mark adult consensus footprint, **181.5 Mb** | 1e4 | `261101_HM_in_loops` |
| DEG up/down | loops {up,down,inv} | label-shuffle | DEG_all (14,695) | 1e6 | `261101_HM_in_loops/DEG_in_loops` |
| loops up/down/inv | {A,B,PC1↑,PC1↓} | label-shuffle | loops_all (19,358) | 1e6 | `261026…/Fig1_loop_in_cmpt` (shown transposed) |

## Developmental — P12 features in P13 compartments
| query | targets | engine | universe (n) | ntimes | run |
|---|---|---|---|---|---|
| H3K27ac (P12) up/down | {A,B,PC1↑,PC1↓}_P13 | label-shuffle | H3K27ac P12 consensus (29,402) | 1e6 | `261105_P13_HM_in_cmpt` |
| H3K27me3 (P12) up/down | " | label-shuffle | H3K27me3 P12 consensus (25,630) | 1e6 | " |
| H2AK119ub (P12) up/down | " | label-shuffle | H2AK119ub P12 consensus (38,179) | 1e6 | " |
| DEG (P12) up/down | " | label-shuffle | DEG_all P12 (13,967) | 1e6 | " |
