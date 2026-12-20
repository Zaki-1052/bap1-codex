# Figure 4: Development consolidates the compartment, and Bap1 loss blunts it

*Reorganized 2026-12-06 to match the current layout. The old Figure-6-era layout (trans self-association,
example loci, trans-diamonds, ring1b, screens) is in `../_archive/Figure4_cleanup_2026-12-06/` (archive deleted 2026-12-07)
(`MANIFEST.tsv` lists every move). The directory is still named `Figure4_development`.*

**Take-home.** From P12/13 to adult the genome sharpens its A/B compartments — segregation score 2.07 → 3.22,
driven by A-A in trans (B-B self-associates in cis, not trans). Active (H3K27ac) and H2Aub self-association climb
with maturation while progenitor H3K27me3 trans self-association recedes as K27me3 regions relocate A → B. Bap1
cKO blunts this: it holds K27me3 A→B flip loci in A (ΔPC1 held ↔ retained trans affinity, ρ = 0.90).

## Panels

Letters follow the current layout. **No letters are drawn in the exports**; they're added in Illustrator.
Every panel is built here — none are local.

| Panel | File stem (`figures/`) | Content | Data (`results/`) | Upstream generator |
|---|---|---|---|---|
| A | `F4A_distance_decay` | Cis contact decay (refstyle KDE), P13 / adult × control / cKO, 10 kb | `F4A_distance_decay_10kb.csv` | `dev_distance_decay_10kb.py` |
| B | `F4B_compartment_saddle` | PC1-rank compartment saddles, cis & trans, P13 \| adult \| log₂(adult/P13); B-B / A-A corners | `F4B_compartment_saddle.npz` | `dev_saddle_cis_vs_trans.py` → `render_saddle_cis_vs_trans_diff.py` |
| C | `F4C_compartment_segregation` | Compartment segregation score (top 20%), control vs cKO, P13 / adult (2.07/1.96 → 3.22/3.14) | `F4C_compartment_segregation.csv` | `dev_compartment_strength.py` |
| D | `F4D_segregation_WT_trajectory` | Control genome-wide mark segregation score (top 10%), trans + long-cis, P12/13 → adult | `F4DE_mark_selfassoc_dev.csv` | `mark_selfassoc_dev.py` |
| E | `F4E_segregation_KO_effect` | log₂(cKO/control) of the same score, ± delete-one-~20 Mb-segment jackknife SE | `F4DE_mark_selfassoc_dev.csv` | `mark_selfassoc_dev.py` |
| F | `F4F_pc1_by_costate` | PC1 by costate class (K27me3-only / UbMe3 / H2Aub-only / UbAc / K27ac-only), control vs cKO, P13 / adult | `F4F_pc1_by_costate.csv` | `render_f6_pc1_costate.py` `class_arrays()` |
| G | `F4G_k27me3_pc1_by_cko_direction` | Significant K27me3 DiffBind peaks (one row per 25 kb bin) at their control PC1, split by ΔK27me3 direction in cKO (up = Fold > 0 = gained in cKO; labels fixed 2026-12-19). Adult up 1,877 (median PC1 +0.34) / down 2,978 (−0.15); P13 up 2,645 / down 2,733 | `F4G_k27me3_pc1_by_cko_direction.csv` | `stage_fig4_data.py` (K27me3 DiffBind + HOMER control PC1) |
| H | `F4H_k27me3_bothage_flip` | Control PC1 at adult vs P12/13, K27me3 both-age bins (n=7,128); 1,414 A→B flip bins → 816 loci | `F4H_k27me3_bothage_flip.csv` | `stage_fig4_data.py` = `held_in_A_derivation.py` SELECT |
| I | `F4I_held_in_A_consequence` | Δ trans-affinity (cKO−ctrl) vs cKO ΔPC1 at the 816 flip loci; ρ = 0.90 | `F4I_flip_loci_master.csv` | `held_in_A_derivation.py` (via `blunt_vs_transA.py` → `flip_loci_p13_transaff.py`) |

Build: `Figure4_compute.ipynb` (runs `scripts/stage_fig4_data.py`) → `Figure4_plot.ipynb` (reads `results/` only).
Kernel = `cooltools` env.

### Things to check in the layout
- **G** is from the exploratory A-vs-B / `ko_disrupts` analysis, rebuilt here: significant **K27me3 DiffBind peaks**
  (FDR < 0.05; `diffbind_rep/fullpeak_diffbind/{P12,adult}_H3K27me3_annotated.xlsx`), each placed at its control PC1
  (HOMER 25 kb bin), split by the direction of the K27me3 change in cKO.
  > **⚠ BUG (found 2026-12-19, not yet fixed): the up/down labels in the current F4G export are SWAPPED.** DiffBind
  > `Fold` = Conc_mut − Conc_ctrl = **log₂(cKO/control)** (r = 0.999 in both K27me3 files; bigwig check: "up" peaks have
  > median log₂(mut/ctrl) = −1.62). `stage_fig4_data.py` wrongly assumes log₂(control/cKO) and labels Fold < 0 "up".
  > Correct rule: Fold > 0 = K27me3 **up** in cKO. See `../METHODS_AUDIT_2026-12-19.md`.
  Panel n's are bin-deduplicated (current export, labels as drawn: P12/13 "up" 2,733 / "down" 2,645; adult "up" 2,978 / "down" 1,877).
- **D vs E:** D plots the WT score `selfassoc_score_WT`, E plots `log2_KO_over_WT`, both from `mark_selfassoc_dev.csv`
  (top-10 corner, blacklist-masked). H2Aub = purple, H3K27me3 = orange, H3K27ac = green; trans solid, long-cis dashed.
- **H / I** are the SELECT and CONSEQUENCE sub-panels of the 3-panel `held_in_A_derivation.py` figure (the STRATIFY
  middle panel is dropped). n's match exactly (7,128 both-age → 1,414 flip bins → 816 loci; ρ = 0.90).

## Files other figures read (don't move or rename)

| File / module | Read by |
|---|---|
| `results/dev_distance_decay_marks.csv`, `scripts/dev_distance_decay_marks.py` | Fig 3 panel D; Supp S7 |
| `scripts/dev_peakbed_selfoe.py`, `scripts/artifact_mask.py` | Fig 7 `ring1b_distance_decay.py` (imports the module) |
| `results/k119ub_crossdecomp_distance_P13_25kb.csv`, `scripts/{render_f6f_crossdecomp,k119ub_crossdecomp}.py` | Supp S4 (`F4F_distance_selfOE_classes_P13`) |
| `results/dev_distance_decay{,_10kb}.csv`, `scripts/{dev_distance_decay,dev_distance_decay_10kb,replot_decay,plot_decay_marks,transplant_kr}.py` | Supp S7 |
| `scripts/dev_compartment_strength.py`, `scripts/pg_compartment_locus_final.R` | Supp S8 |

### Not in this figure (archived)
The old trans/consolidation story and its ~290 files — example loci and trans-diamonds (`pg_*`, `*_transvis.R`,
`*_partner_modulation`, `hmga2/kcnma1/irx2/sp5`), ring1b panels (belong to Fig 7 / Supp S9), the K27me3 switch/pair
screens, cis:trans-ratio, pileups, costate gene-content, breadth galleries, and the `render_f6a/b` /
`render_f6_pc1_costate_koviolin` renders (superseded by `Figure4_plot.ipynb`) — are in
`../_archive/Figure4_cleanup_2026-12-06/` (archive deleted 2026-12-07).

## Reproduce (inputs · environment · run order)

**Environment.** Notebook kernel = `cooltools` conda env; some staging uses `hictk` (`/home/ubuntu/miniconda3/envs/hictk/bin`); locus panel uses R (`pg_compartment_locus_final.R`).

**Inputs:**
- Hi-C: adult `/data2/rs_256/hic/cool/{ctrl,mut}_merged.mcool`; P13 `/data2/rs_256/hic/cool/P13/{ctrl,mut}_merged.mcool`
- Loops: `/data2/rs_256/hic/master_annotated_loops.tsv`
- Marks (panel G): significant K27me3 DiffBind peaks `/data2/rs_256/hic/cool/cooltools/mark_saddle/diffbind_rep/fullpeak_diffbind/{P12,adult}_H3K27me3_annotated.xlsx` (FDR<0.05; Fold = log2(cKO/control), Fold>0 ⇒ up in cKO — the current F4G code has this backwards, see BUG note above); consensus `/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/P12/P12_K27me3_ctrl.bed`

**Run order:** `scripts/stage_fig4_data.py` (+ `dev_compartment_strength.py`, `dev_saddle_cis_vs_trans.py`→`render_saddle_cis_vs_trans_diff.py`, `dev_distance_decay*.py`, `pc1_insulation_by_class.py`/`_peaklevel.py`, `held_in_A_derivation.py`) → `results/` → `Figure4_plot.ipynb`.

**Key params:** saddles 25 kb (cis) / 100 kb (trans); distance-decay 10 kb; Cre/chr8 mask via `artifact_mask.py`. Panel G counts: P13 up7067/down3182, adult up4776/down2287.
