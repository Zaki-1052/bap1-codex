<!-- reviews/audit_contacts/loops/reproduction.md -->
# Native raw loop checks

Use the [shell setup](../reproduce.md). The permanent inputs are the original six pre-merge result tables in the lab's synchronized `mariner_hi-c/loops/outputs/` tree, the matching BEDPEs, archived extraction and DGE metadata, 12 per-library Juicer files in `/data2/rs_256/hic/GENOVA/hic/{adult,P13}_reps`, the current [3 × 3 reproduction](../../../investigations/contacts/audit.md), and the other files listed in the audit logs. The retained windows from that reproduction must be available under `work/retained/contacts/` for the raw-count equality check. [Source checksums](inputs.tsv)

### Exact commands

These commands were issued individually. They preserve the original source files. Re-run the steps in a separate working copy with a fresh results directory. The original name was `loops` and the logs were kept one level above it. The shell [wrapper](../loop_check.sh) accepts a different destination for convenience.

```bash
"$PY" -u candidates.py loops >candidates.log 2>&1
env PATH="$MARINER/bin:$PATH" "$MARINER/bin/Rscript" --vanilla native.R adult loops >native_adult.log 2>&1
env PATH="$MARINER/bin:$PATH" "$MARINER/bin/Rscript" --vanilla native.R P13 loops >native_P13.log 2>&1
"$MARINER/bin/Rscript" --vanilla old.R loops >old.log 2>&1
"$PY" -u check_h5.py loops >check_h5.log 2>&1
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/R_pg Rscript --vanilla classes.R loops >classes.log 2>&1
"$PY" -u identity.py loops >identity.log 2>&1
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/diffHiC Rscript --vanilla refit.R loops >refit.log 2>&1
"$PY" -u selection.py loops >selection.log 2>&1
```

[Graph construction](../candidates.py) uses scipy's sparse connected components. The maximum of two distances must be at most 10 kb. Matching each point's first and second coordinate under this rule recreates the archived graph, including chains and ties. The former FDR is used solely for the historical branch. [Fresh extraction](../native.R) processes a single native chromosome at a time using strawr. It compiles [a sparse pixel accumulator](../pixels.cpp) locally through Rcpp. The accumulator checks coordinate alignment and upper-triangle order. For each age, sample and resolution the script compares all the formerly tested 3 × 3 windows with the saved reproduction. Each first replicate also receives direct scalar checks at two chromosome 8 windows per resolution. Each native window table retains raw counts by sample, old statistics and coordinates for every candidate in the original per-resolution result sets. The `cluster` ID is only unique within age, starts at zero, and has no chromosomal meaning.

The initial strawr probe used an unavailable accessor ([error](../straw_info.log)). Inspecting the package exports gave `readHicBpResolutions` ([probe](../straw_probe.log), [compile test](../compile.log)). Graph validation initially compared the same values in different row orders ([initial attempt](../candidates_order.log)), then accessed a new indicator through a copy made before the field was assigned ([second attempt](../candidates_field.log)). The corrected [run](../candidates.log) compares sorted components and checks every representative. No output from an unsuccessful run enters a downstream result.

The printed-panel check was run as `"$PY" -u category_audit.py loops >category_audit.log 2>&1`. It uses the local `pdftotext -layout` and current shared PDF files. The first HDF5 check assumed an incorrect dimension order and [halted](../check_h5_layout.log) before any analysis. After inspecting the actual layout, the script reads the sole four-dimensional assay as 5 × 5 × 6 × loops and permutes axes before comparing sums. The [corrected check](../check_h5.log) succeeded at both ages and all resolutions.

The following stages complete the analysis. Each was run separately after its prerequisite data became available.

```bash
env PATH="$MARINER/bin:$PATH" "$MARINER/bin/Rscript" --vanilla compare_vc.R loops >compare_vc.log 2>&1
"$PY" -u match_ranking.py loops >match_ranking.log 2>&1
"$PY" -u plot_finest.py loops >plot_finest.log 2>&1
```

* The [within-genotype residual check](identity.tsv) found a surprising negative same-label correlation at 25 kb for early ctrl_M1 when comparing VC 3 × 3 counts with raw 3 × 3 counts. These residuals remove the mean of each loop in its genotype, and the two normalizations act differently on library-specific variation. The same raw early files have VC vectors. A direct [matched extraction](../compare_vc.R) at all 2,900 early chr8 opportunities reproduced the original VC 5 × 5 sums in all six libraries, 17,400/17,400 exactly. This contradicts a simple file swap at these windows. Adult Juicer files list KR and NONE. I did not independently reconstruct adult VC values from those files. [VC table](vc_check.tsv) · [R log](../compare_vc.log) · [Residuals](../identity.log)
* The first [selection run](../selection_first.log) calculated an unused width-matched ratio for a sparse anchor class and emitted a log-zero warning in one resampling calculation. It also inferred a mixed type in an unused field. I removed that calculation for the class summary and explicitly declared the nullable Boolean. The [rerun](../selection.log) produced byte-identical class, correlation, association, call and transition tables. Earlier code snapshots are in [archive](../archive/).
* An initial [eligibility assertion](../match_ranking_eligibility.log) exposed two adult and three P13 complete components absent from the current lab table. The [diagnostic](../match_ranking.py) now restricts to components present in that table after verifying all-candidate opportunities. The count comparisons keep the pooled models unchanged. Groups use the set of resolutions, then additionally chromosome, then additionally floor(log₂(finest span / 50,000)). Groups with a single winning resolution remain fixed. The exact expectation weights each candidate's observed score by that resolution's frequency among the historical choices in its stratum. Simulated assignment means were checked against these expectations.
