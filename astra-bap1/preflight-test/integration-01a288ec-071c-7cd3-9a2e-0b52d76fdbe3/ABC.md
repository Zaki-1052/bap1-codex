# ABC project location preflight

Project directory verified by listing: `/data2/codex/repos/mariner_hi-c/abc/`. Its README identifies it as the differential Activity-by-Contact (ABC) enhancer–gene linkage project for BAP1-KO and WT mouse cerebellum. I read the README and searched the getting-started documentation for named output paths. All paths below are relative to that ABC project root unless explicitly absolute.

## Documentation and implementation paths

Listed and verified present:

- `README.md`: project overview, pipeline steps, commands and file inventory.
- `docs/getting_started.md`: ABC workflow setup and documented prediction locations.
- `docs/methods.md`, `docs/abc-prd-v2.md`, `docs/abc-execution-plan.md`, `docs/abc-analysis-context.md`.
- `docs/steps5-7-9-abc-pipeline-results.md`, `docs/step9b-paired-anchor-analysis.md`, `docs/step10-k119ub-abc-correlation.md`, `docs/step11-enhancer-subset-analysis.md`.
- `ABC-Enhancer-Gene-Prediction/workflow/Snakefile` and the sibling `rules/`, `scripts/`, `envs/` directories.
- `repo/config/config.yaml`, `repo/config/config-biosamples-mm10.tsv`.
- `scripts/step4_run_abc.sb`, `scripts/step5_qc.sb`, `scripts/step6_delta_abc.py`, `scripts/step7_rnaseq_integration.py`, `scripts/step9_cross_reference.py`, `scripts/step9b_paired_anchor_analysis.R`. The listed scripts directory also contains step 0 preparation, K119ub preprocessing, and steps 10–16 downstream scripts.
- `reference/`, with `mm10_genes.bed`, `mm10_tss.bed`, `mm10_merged_blacklist.bed`, `mm10_ubiquitous_genes.tsv`.

Related documentation filenames located by repository-wide Markdown filename search include `/data2/codex/repos/lab_notes/abc-docs.md`, `abc-step-4-outputs.md`, `abc-execution-plan.md`, `abc-prd-v2.md`, and `abc-analysis-context.md` (all in the same lab_notes directory). Their contents were not surveyed.

## Principal outputs

Both `repo/results/WT_cerebellum/Predictions/` and `repo/results/KO_cerebellum/Predictions/` were listed successfully. Each contains:

- `EnhancerPredictionsFull_threshold0.02_self_promoter.tsv`
- `EnhancerPredictions_threshold0.02_self_promoter.tsv`
- `EnhancerPredictionsFull_threshold0.02_self_promoter.bedpe.gz`
- `EnhancerPredictionsAllPutative.ForVariantOverlap.shrunk150bp.tsv.gz` and a corresponding `.tmp` file
- `EnhancerPredictionsAllPutativeNonExpressedGenes.tsv.gz`
- `GenePredictionStats_threshold0.02_self_promoter.tsv`

Both corresponding `Metrics/` directories exist.

The README lists downstream files in `results/`. Directory listing verified these present:

- `delta_abc_all_pairs.tsv`, `delta_abc_significant.tsv`, `delta_abc_annotated.tsv`, `delta_abc_with_rnaseq.tsv`. Each also has `_crefiltered.tsv` and `_cre_removed.tsv` versions.
- `gene_level_summary.tsv`.
- `k119ub_enhancer_signal.tsv`, `k119ub_abc_enhancer_merged.tsv`, `k119ub_abc_correlation_summary.tsv`.
- `discordant_gene_characteristics.tsv`, `loops_with_gene_assignments.tsv`, `paired_anchor_matches.tsv`, `paired_anchor_all_matches.tsv`.
- Directories `results/enhancer_subset_analysis/`, `results/loop_type_at_subsets/`, `results/paired_anchor_plots/` and `results/figures/`. The latter contains all six README-named subdirectories plus individual PDF/PNG figures.

## Missing and incomplete checks

The getting-started document names an unthresholded file, `EnhancerPredictionsAllPutative.tsv.gz`. The exact name is absent in both listed WT and KO prediction directories. The other putative prediction filenames above are present. I did not determine whether the documented file exists elsewhere or infer equivalence between files.

The ABC project and paths above were found in synchronized repositories. No external source, HPC location, code or result content, figure content, logs, scientific correctness, or completeness of the synchronization was tested. The report establishes directory and filename visibility only. The actual model identifier was not available to this delegate.
