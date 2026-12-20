<!-- investigations/em_strands/reproduce.md -->
# Reproducing the adult EM-seq strand analysis

[Scientific summary](README.md) · [Method](methods.md) · [Why these tests](plan.md). All code runs locally under [the activation file](../../code/activate.sh). The assessment uses the actual panel supplied by Zara, eight previously identified pooled EM-seq libraries and original [coordinate conventions](../direction/reproduce.md). New names for run logs avoid replacing old ones. No whole-genome EM-seq file is required to verify the regression. These measurements are private lab data.

## Inputs by stage

1. **Export and site identity.** The [coordinate request](../direction/external_check/README.md) is frozen. The returned [ZIP](input/cg_strands.zip) is the actual input. See [the earlier sampling stage](../direction/select_targets.py) for the 15% and 0.5% draws. The analysis checks the [original label and sequence table](../direction/results/em_panel.parquet) by exact hash. Keep this file from the original revision for this analysis. A re-encoded Parquet file can have the same values but a different hash. Rebuilding the underlying masks and catalog is part of [the sequence study](../sequence/reproduce.md) and [normal definitions](../acquisition/reproduce.md). The release reader also needs the [matched animals](../cohorts/results/deep_EM_evoC.tsv), [sample table](../noncg/results/deep_meta.tsv), [pUC19 counts](../assay_qc/em_control_calls.tsv.gz) and indexed mm10 FASTA. The primary R cross-check uses the supplied [reference labels](results/reference_labels.tsv.gz), FASTA and three original public supplementary workbooks named directly in [the script](reproduce.R). Those are available through the URLs and versions in the [substrate study](../sequence/reproduce.md).
2. **Primary effects.** Generate the verified biochemical preference array in `work/retained/sequence/profiles.npz` as in the substrate study. No outcome is used to estimate these scores. The [same libraries in different chromatin subsets](sides.py), [shared variance](shared.py) and [proportional comparisons](proportions.py) use the same inputs. The [control analysis](plasmid.py) also needs the pUC19 FASTA used in [the earlier investigation](../assay_qc/README.md).
3. **Label exchange.** Requires the control and mutant fields per window in `work/retained/acquisition/tiles/` generated in the earlier study. Recomputes the direction following every adult label exchange. The control selection uses different adult donors from the EM pair being evaluated. Both roles are rotated.
4. **External alignment.** For `join.py P39` run the normal reference, four adult cortical libraries and per-chromosome checks in [the strand study](../direction/reproduce.md), [nanopore](../nanopore/reproduce.md), [P12 and adult counts](../counts/methods.md) and [P7/P21 Methbase reference](../../reviews/mixture_critique/reproduce.md). A separate `both` stage can add the eight P0 cortical libraries after those extractions complete. It produces different files. The P39 result is used for the observations reported here. The [joined matrix identity](results/reference_P39.tsv) and [shared count table](results/links_P39.tsv) include 19 autosomes. Its arrays are all in the same original target order. A raw entry of zero reads stays unmeasured.

## Commands from the workspace root

For an ordinary check on the existing data, keep the original files intact by working on a copy with its own configured output root. Set `RESEARCH`, `WORK`, `REPOS` and `MARINER` before activation as needed. The three Python files for reference construction treat the download and retained names as relative to `WORK`. Reuse the original read-only [software installations](../../environments/) or a rebuilt equivalent. [Exact R versions](../../logs/em_reconstruct_typed.log) are recorded. `joblib` warns that it will work serially on this system. None of the strand regressions requires multiprocessing.

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/em_strands"
"$PY" -u "$d/release.py"
"$PY" -u "$d/primary.py"
"$PY" -u "$d/plasmid.py"
"$PY" -u "$d/sides.py"
"$PY" -u "$d/shared.py"
"$PY" -u "$d/proportions.py"
"$PY" -u "$d/exchange.py"
"$PY" -u "$d/labels.py"
"$MARINER/bin/Rscript" --vanilla "$d/reproduce.R"
"$MARINER/bin/Rscript" --vanilla "$d/coverage.R"
"$PY" -u "$d/join.py" P39
"$PY" -u "$d/partners.py"
"$PY" -u "$d/empirical.py"
"$PY" -u "$d/balance.py"
"$PY" -u "$d/figure.py"
~~~

[Release](../../logs/em_panel_integrity.log) · [Primary prediction](../../logs/em_prediction.log) · [Plasmid](../../logs/em_plasmid.log) · [Both sides](../../logs/em_sides.log) · [Cross-products](../../logs/em_shared.log) · [Proportions](../../logs/em_proportions.log) · [Label exchange](../../logs/em_exchange.log) · [Bridge table](../../logs/em_labels.log) · [First R attempt](../../logs/em_reconstruct.log) · [R check](../../logs/em_reconstruct_typed.log) · [Second depth reader](../../logs/em_R_depth.log) · [Reference join](../../logs/em_references.log) · [Same-location projections](../../logs/em_partners.log) · [Empirical age test](../../logs/em_orient_age.log) · [Balance](../../logs/em_balance.log) · [Figure](../../logs/em_figure_clean.log).

I inspected the PDF after moving the labels for the normal-loss group apart. The plot reads every symbol from the [coefficient](results/figure_coefficients.tsv) or [signed groups](results/figure_strands.tsv) table and verifies the latter against the individual assignments. The chromatin subsets in these files use the same labels as `sides.py`. In the [joined estimates](results/partners.npz), the order of terms is `B_WT, B_mut, B_delta, other_WT, other_later, other_delta`. In the cortical comparison the external columns are control, cKO and their difference at P39. Unavailable columns of a single-age reference are NaN.
