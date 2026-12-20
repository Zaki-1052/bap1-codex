# Supplementary Figure 1 — data quality / compartments

*Rebuilt 2026-12-06 into `S1_compute.ipynb` → `S1_plot.ipynb` (reads `results/` only), letter-free panels.
New supplement numbering: this is **S1** (unchanged). Panels written to `panels/`.*

**Take-home.** Bap1 cKO shifts compartment PC1 at many 25 kb bins (adult more than P13) but preserves global A/B
organization (P13 R² = 0.99, 3.8% sign switches). Replicates separate by genotype on compartment-PC1 (PC1 77% P13,
89% adult). The PC1 moves line up with the chromatin/RNA changes (panel F).

## Panels

**No letters are drawn in the exports.**

| Panel | File stem (`panels/`) | Content | Data (`results/`) |
|---|---|---|---|
| A, B | `S1_pc1_volcano` | PC1-change volcano, P13 \| adult: ΔPC1 (cKO−ctrl) vs −log₁₀ adj p from HOMER `getDiffExpression.pl -pc1` (limma, BH; verbatim, masks only subset — switched from Student t + BH on 2026-12-19). P13 15,732↑/17,449↓; adult 19,622↑/26,753↓ (FDR < 0.05) | `S1_pc1_diff_{P13,adult}.csv` |
| C | `S1_pc1_wt_vs_ko_P13` | P13 PC1 cKO vs control, R² = 0.99, 3.8% switches highlighted | `S1_pc1_diff_P13.csv` |
| D, E | `S1_replicate_PCA` | compartment-PC1 replicate PCA (autosomes), P13 (77%/12%) \| adult (89%/4%) | `S1_pca_{P13,adult}.csv`, `S1_pca_variance.csv` |
| F | `S1_overlap_cmpt_P13` | P13 differential marks/RNA × compartment & PC1-change regions (label-shuffle); colour log₂OR, dot = % in region, pink = n.s. | `S1_overlap_cmpt_P13.csv` |

Build: `S1_compute.ipynb` (runs `stage_s1_data.py`) → `S1_plot.ipynb`. Kernel = `cooltools` env.

### Notes
- **F** is the **P13** label-shuffle overlap (`261105_P13_HM_in_cmpt/P13_HM_in_cmpt_fullpeak`): P12 differential HM
  peaks + P12 DEGs (query) in P13 compartment/PC1 regions. 7 n.s. cells (A-compartment row mostly n.s. — the
  trivial background; B-compartment × H3K27me3; PC1 down × RNA down).
- **A/B panel order** here is P13 | adult to match the layout.

### Off the current S1 layout (pending placement in the renumber)
The old S1 dir also held panels not in this layout — they likely belong to later supplements or are superseded by
main figures; **not archived yet** (deletion pass after the full supplement map is set):
`nar_fig1E_scaling`, `nar_fig1F_compartment` (NAR replicate scaling / compartment saddle), `S1_GO_TAD_{BP,CC}_butterfly`
(TAD GO), `S1_ARA/ATA` GENOVA, `LIVE_dIR_by_compartment`, and `compartment_switch_differential_25kb_{K27me3,K119ub,K27ac}`
(the ΔPC1-vs-Δaffinity scatters — now **main Fig 5 E/F**). The generators `pc1_volcano_switch.py` /
`replicate_pca_compartment.py` are superseded by this notebook but kept as provenance.

## Reproduce

**Env:** `cooltools` kernel (`/home/ubuntu/miniconda3/envs/cooltools/bin/python`).

**Inputs:** compartment PC1 (25 kb eigenvectors from adult/P13 coolers, computed in `stage_s1_data.py`); P13 overlap = `/data2/rs_256/workdir/overlap/runs/261105_P13_HM_in_cmpt/P13_HM_in_cmpt_fullpeak/P13_HM_in_cmpt_fullpeak_combined_results.csv` (label-shuffle hypergeometric).

**Run:** `S1_compute.ipynb` (calls `stage_s1_data.py`) → `S1_plot.ipynb`.
