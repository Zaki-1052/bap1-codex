<!-- research/reviews/audit_methylation/reproduce.md -->
# Reproduction and repair guide

The lab source files in repos were read-only for this review. All generated tables, scripts and logs are in this review directory. The primary goal was a close-out audit of existing claims and data, so the legacy q calls and measurement definitions are retained for exact diagnosis, then their limitations are addressed explicitly.

## Run all corrections

On the lab EC2 workspace, from /data2/codex, use the following commands. The Python scripts use the existing Astra scientific environment and the base-R replacement uses the designated mariner R installation. Set the output initially to a new or empty directory so earlier archived results remain available for comparison.

```bash
source research/code/activate.sh
export POLARS_MAX_THREADS=1
export ARROW_NUM_THREADS=1
export TMPDIR="$WORK/scratch/audit_methylation"
export MPLCONFIGDIR="$TMPDIR/mpl"
mkdir -p "$TMPDIR"
audit=research/reviews/audit_methylation
results="$audit/reproduced"
mkdir -p "$results"

"$PY" -u "$audit/gst_legacy_overlap.py" --output "$results" > "$results/overlap.log" 2>&1
"$PY" -u "$audit/gst_gene_audit.py" --output "$results" > "$results/gene.log" 2>&1
"$PY" -u "$audit/legacy_versions.py" --output "$results" > "$results/versions.log" 2>&1
"$PY" -u "$audit/compartment_audit.py" --output "$results" > "$results/compartment.log" 2>&1
"$PY" -u "$audit/shift_category_audit.py" --output "$results" > "$results/shift.log" 2>&1
"$PY" -u "$audit/age_and_peaks_audit.py" --output "$results" > "$results/age.log" 2>&1
"$PY" -u "$audit/model_audit.py" --output "$results" > "$results/models.log" 2>&1
"$PY" -u "$audit/emseq_handoff_audit.py" --output "$results" > "$results/emseq.log" 2>&1
"$MARINER/bin/Rscript" --vanilla "$audit/correct_gene_handoff.R" "$ASTRA_ROOT" "$results/portable_correction" > "$results/handoff.log" 2>&1
"$PY" -u "$audit/plot_corrections.py" --results "$results" --output "$results/figures"
```

The archived run used the same commands with output at results/ and logs adjacent to the scripts. All scripts except the R replacement and age test use relative paths resolved from their own location. The latter also resolves from its own location and imports the shared paths from gst_legacy_overlap.py. The R replacement requires an explicit workspace root and output directory. The model audit requires the scratch-retained non-CG signals at work/retained/noncg/legacy/signals.parquet, whose regeneration is documented in [the primary non-CG methods](../../investigations/noncg/METHODS.md). The other Python scripts use the synchronized source files and existing primary results retained under research. See [checksums](sources.tsv) for important input and script files. [source_manifest.py](source_manifest.py) regenerates the checksums in this review folder. [Software versions](software.tsv) are recorded from the actual environment.

A Python run initially failed in gst_gene_audit.py because joining through an unnamed index dropped the expected gene column name. The reanalysis was corrected to set that index name explicitly and the script ran through all stages. The failure output is retained as gene_initial_failure.log. The optional §23/24 reproduction initially used BFGS that failed its optimizer precision check. The corrected run uses the standard binomial GLM in statsmodels and checks convergence before reporting. Its first AUC assertion used a tolerance of 1e-8 against the original pROC result. The two implementations differed by 7.4e-6 for the baseline-only model, with 18,402 observations, as expected from small numerical differences and tied predictors. This was narrowed to a comparison tolerance of 1e-5. See models_initial_failure.log and models_initial_GLMAUC.log. The original lab tables were not affected by these debug attempts.

## How to repair the original R pipeline later

The tested, standalone [replacement](correct_gene_handoff.R) is intended for reviewing and integrating the corrected handoffs. It generates new names for the consolidated outputs under a separate destination. It does not require sourcing the original interactive session or writing to the lab tree. The following source edits are the corresponding small repairs if Zara prefers to keep the original plotting workflow.

1. **Section 11.** The existing significant-only mC-GST correlation table may still be used for its original purpose. Add a new all-assigned GST export from the full mecp2_gene object immediately after aggregate_mecp2_by_gene. Store the selected peak's own nearest_fold and nearest_fdr, mean_fold, n_peaks and the count of gain/loss peaks. Use the replacement's all-assigned lookup as the reference schema (mecp2_gene_level_all_assigned.tsv). For the DNA-only coordinated classification, independently join mc_dmr_raw and hmc_dmr_raw on chr, start, end and gene. Use the interval-paired classification and do not require a GST peak. Keep an explicitly named GST-annotated coordinated subset for panels that require GST values.
2. **Section 59.** At lines 35–47 replace the significant-only cache dependency with the all-assigned GST export. At lines 81–102 compute any new weighted estimate using positive linear weights from 2^Conc, with its own column. Do not overwrite the meaning of mecp2_mean_fold. Keep the original peak-mean Fold, nearest Fold and nearest FDR separately. Add GST_tested and explicit nearest/any direction status. In lines 115–128 preserve these columns in the master and validate the join cardinality. The new §59 table also distinguishes H2AK119ub gene coordinates from DNA region coordinates.
3. **Section 60 and §86 profile panels.** For the existing nearest-peak status grouping use mecp2_nearest_fold and mecp2_nearest_fdr together. A missing peak is classified as no assigned peak or excluded from the measured comparison, with its count recorded. Keep the previous three measured categories for the violin and summary, then regenerate the status tables. If a gene can have both up and down peaks, display that category in the any-peak analysis. The R replacement provides descriptive profiles for both nearest and any assignment definitions.
4. **Section 74 and related intersections.** Use the DNA-only paired classification and a joint assay population when comparing GST with DNA. Use complete DNA-only records when describing neuronal DNA without GST. The all-measured joint universe and exclusive-count tables in the replacement reproduce the intended set-intersection calculation without selecting on mC significance for GST eligibility. The any-up and nearest-up definitions are reported separately. Do not compare their odds ratios to those from unmatched universes as if directly comparable. In §76/78/83/84 use the same independent DNA record classification when forming gene groups. For §83F/84 age-specific comparisons, eligibility should derive from the age assay's tested regions, with untested loci treated distinctly from below-threshold findings.
5. **Section 11a and §83C.** For each DNA DMR interval, retain both overlap booleans from countOverlaps. Export counts for all four possible outcomes up only, down only, both, neither. Fisher tables answer either any-up vs no-up, any-down vs no-down, or up-only vs down-only conditional on a single direction. The Python corrected result supplies all three and explicit denominators. Regenerate the plot and remove the original unconditional OR guard.
6. **Section 67.** Name the category exactly as the tests define it (any significant GST-associated gain and mC q≥.05). Keep the candidate and background evaluation rules explicit, and describe H2AK119ub point estimates as relative change. Use the existing CAC and count-model evidence when interpreting this cohort. A gene-body non-significant mC test cannot establish local ligand equivalence.
7. **Section 71.** Place separate labels on the two opposite-sign component groups before computing log ratios, or use the two component differences directly. Include all eligible observations in the component model, with separate reporting for same-direction effects. Remove the pooled zero-variance claim. Keep the ratio only where its denominator magnitude and direction are meaningful.
8. **Sections 29/90/91 and 78.** Rename the legacy compartment groups positive and negative PC1 shift and define actual sign transitions independently. Remove mediation path-ranking claims and provide the observed correlation or prediction relationship. Compare slope estimates directly between neuronal and non-neuronal groups with genomic sensitivity or pool-aware models. Label M+H as classified modification.
9. **Section 77/83E.** Replace the 22% wording with conditional paired log₂ effect difference +.344 and document selection and overlap matching. A direct common-region genotype-by-age analysis is needed for the global trajectory claim.

These changes require regenerating affected legacy figures as a group. The numerical corrected tables in this audit can be reviewed independently first. The affected legacy plots and claims are listed in [the impact register](impact.md).
