<!-- investigations/polycomb/reproduction.md -->
# Reproducing the Polycomb analyses

[Scientific overview](README.md) · [Prior tests and decisions](questions.md) · [Stage methods and diagnostics](workflow_notes.md) · [Ordered commands](code/rebuild.sh) · [Executed commands](results/records/executions.tsv) · [Current input and output checks](code/ledger.py)

The work combines a reanalysis of the laboratory data with independent reference measurements. The original processing used the laboratory mm10 alignment index for the murine neuronal data. The alternate index in the paired sensitivity analysis has additional unmasked sequence on every autosome. Keep the two versions separate when interpreting coverage or trying to reproduce numerical results. See the [reference comparison](reference_check.md).

## What is needed

Use the downloaded research tree, the matching synchronized projects, the original read-only laboratory sources and the shared analysis products or their rebuilds. The TSVs and figures under this investigation are readable without the sequencing data. To remeasure sites, use the same mm10 signal and CG grids and the same external files. Large derived data stay under `work/retained/polycomb/`. The paired RING1B files and the four unmodified Laas acetylation BigWigs there are also used in the primary work. Preserve those files if rerunning only this study.

| Material | Source and preparation |
|---|---|
| Mouse genomes, GTFs, primary signal, compartment and CG tables | [Shared measurement code](../../code/core/README.md), [input directory map](../../manifests/inputs.tsv), [chromatin catalog](../../manifests/chromatin_tracks.tsv), [reference and mask sources](results/reference_mask_inputs.tsv) |
| Adult and P12 evoC count export | [Count reconstruction](../counts/), [site comparison input hashes](results/quant_regions_inputs.tsv) |
| Nuclear RNA, source-assigned reads, 25 kb profiles and contacts | [RNA](../rna/README.md), [contact processing](../contacts/), [source library IDs](../contacts/results/rna_bin_libraries.tsv), [long genes](../long_genes/) |
| Normal developmental sites, reference granule states and chromatin profiles | [Development](../development/), [lineage mapping](../lineage/methods.md), [normal reference comparisons](regional.md), [Zhao tracks](results/takei_zhao_sources.tsv) |
| Mapped P12 H3K27me3 and adult RING1B BAMs | [Sample paths](results/bam_sources.tsv), [validation](results/bam_verified.tsv) |
| H3K36 sample workbook, birth-date and sex strata | [Cohort audit](../cohorts/README.md), [track and index assignments](results/k36_metadata.tsv), [source signatures](results/k36_input_files.tsv) |
| Adult H3K27me3 public source reads | [ENA and NCBI retrieval](code/get_metadata.sh), [raw-pair source metadata](results/public_me3.tsv), [all eight finished sources](results/raw_me3_summary.tsv) |
| H3K27ac, H3K4me3, H3K27me1 and H2AK119ub mapped paired reads | [Parent alignment procedure](../fragments/README.md), [public roster](../fragments/results/public_metadata.tsv). Require every study-specific completion proof. H3K4me3 has four controls and three mutants. |
| Paired mapping comparison | [Parent full reference](../masking/results/unmasked_index.tsv), [both index manifests](results/mask_h3k27_indices.tsv), [16 runs with SRA checksums](results/mask_h3k27_libraries.tsv) |
| Non-CG sites, controls and metadata | [Non-CG study](../noncg/METHODS.md), [coverage and controls](readouts.md) |
| Additional spatial data, granule-cell ChIP, ESC and depleted-cell controls | [Takei](takei.md), [Laas and Shipman](specificity.md), [Parmar](results/parmar_libraries.tsv), [Conway](conway_record.md). Acquisition steps include source checks on the selected files. |

## Environment and placement

Start in the root containing `research/`, `work/` and `repos/`. The [environment file](code/env.sh) imports [the primary activation script](../../code/activate.sh) and places scratch files, Matplotlib data, pip caches and analytical products in the study's directories. On another machine set `ASTRA_ROOT`, `RESEARCH`, `WORK`, `REPOS` and the shared data variables `LAB_PLOTS`, `LAB_NORM` and `LAB_2` before sourcing. Override `PY` and `MARINER` if using different installations. The [private Python and R environments](../../environments/) and Conda archives document the dependencies. The laboratory SRA Toolkit and featureCounts installations are invoked through `conda run`. Their prefixes may be overridden with `TE_ANALYSIS` and `CLEAVE_PREFIX`. The default paths and flags appear in [parmar_metadata.py](code/parmar_metadata.py) and [window_rna.py](code/window_rna.py).

The [Zic loop extraction](code/zic_locus.py) uses the two unannotated 3 × 3 files in `$LAB_2/hic/cool/diffhic/diffhic_troubleshoot/results`, where LAB_2 defaults to /data2/rs_256. Override that directory with DIFFHIC_RESULTS when needed, for example on an earlier copy without the extra diffhic directory. The two expected names are diffhic_3x3_loops_P13.tsv and diffhic_3x3_loops_adult.tsv. Both must match the file size and SHA-256 in [the contact manifest](../contacts/results/map_files.tsv). The [current and historical paths](results/zic_loop_inputs.tsv) give the same coordinate and effect outputs. [Rerun and comparison](logs/zic_loop_current_check.txt).

The laboratory index base defaults to `/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10`. Set `MM10_INDEX` to an identical copy if needed. The paired check also needs `MM10_FULL_INDEX` and its adjacent `.fa` and `.fa.fai`, normally beneath `work/reference_data/mm10_full/`. The parent maintains the compiled [paired-fragment reader](../fragments/pairs.cpp) under `work/retained/fragments/pairs`. The study checks its source digest. The `tools` section compiles three other readers against the private mariner htslib and stages Bowtie 1.2.3 from its public BioConda archive under `work/retained/polycomb/conway/tools/`. Package installation and main reference indexing remain separate from the analytical stages.

Use a fresh study copy for an end-to-end rerun. The original records preserve successful, failed and interrupted analyses. A fresh copy can contain this study's `code/` directory and its source documents in the same relative position under a second `research/` tree, with initially empty `logs/`, `results/`, `figures/`, `work/scratch/polycomb/` and `work/retained/polycomb/`. Many adjacent studies provide the shared ingredients. Preserve their completed files or regenerate them first. Several paths in the outputs are absolute records of the actual run. When relocating an intermediate, regenerate that stage's metadata against the new root rather than retaining a stale completion record. Output tables and disposable scratch products are deliberately reused by later stages.

## Running one section or the full data study

The [section driver](code/rebuild.sh) lists its phase names in dependency order. It implements the final forms of the methods. The original run followed an exploratory order and used concurrent workers. To inspect commands, pass `plan` as the third argument. This mode lists the stages without processing data. An ordinary invocation runs the named section once, performing the stateful checkpoints in sequence until their verified exit. A fresh log prefix distinguishes each run. The script exits on any failing command. It does not interpret an exit-143 interruption as a complete dataset.

```bash
source research/investigations/polycomb/code/env.sh
bash "$PC/code/rebuild.sh"
bash "$PC/code/rebuild.sh" timing example plan
# On an independent copy with all inputs ready
bash "$PC/code/rebuild.sh" tools separate
bash "$PC/code/rebuild.sh" prior separate
```

For the complete analysis execute each section printed by the no-argument invocation, in order. This command block starts with software setup and invokes external archive retrieval. Use it in a fresh tree, not in the copy preserving the field and sample records.

```bash
set -euo pipefail
source research/investigations/polycomb/code/env.sh
sections=$(bash "$PC/code/rebuild.sh" | awk '/^  [a-z_0-9]+$/{print $1}')
for section in $sections; do
    bash "$PC/code/rebuild.sh" "$section" restored
done
```

The shared [alignment study](../fragments/README.md) and the external studies must supply each corresponding input before that section. The [normal H3K27me1 extraction](code/parmar_align.py), [dual mapping analysis](code/mask_compare.py), [depleted-antigen control](code/shipman_full.py) and [ESC comparison](code/conway_align.py) each handle one bounded read-processing step per program invocation. A stopped job resumes from its last completed and verified step. For a single named analytical step, the following example assumes the age- and position-specific samples already exist.

```bash
source research/investigations/polycomb/code/env.sh
bash "$PC/code/log.sh" age_check "$PY" -u "$PC/code/age_interaction.py" raw
```

For R use `"$MARINER/bin/Rscript" --vanilla` with the corresponding R file. In a partial rerun a completed stage can write numerical results under its original filename even if the new execution log has a different name. Keep the historical result tables available for numerical comparison.

## Which execution records matter?

The [normalized inventory](results/records/executions.tsv) records commands, working directories, times, reported exits and links to individual logs. [Entry-program hashes](results/records/entry_scripts.tsv) distinguish historical commands run with an older revision. Each log also records a snapshot of all scripts present at launch. A code revision can change the hash of a script that produced no data, or of a wrapper without changing the method in a downstream scientific program. The [stage inventory](workflow_notes.md), [scientific history](questions.md) and [earlier code](earlier/) explain meaningful changes and the analyses that were rerun. Logs without a terminal record include jobs where the host ended the process before the shell trap wrote a status. The [interruption record](logs/interrupted_raw.txt) distinguishes those cases. The [rebuild audit](results/records/rebuild_audit.tsv) compares normalized plan commands with logged commands. Separate labels on nested workflows, encoded environment assignments, the first direct adult sample, and independently restarted checkpoint workers can differ from the plan. Equality of an entry script alone does not verify all of its dependencies.

The first successful adult H3K27me3 sample was processed with pysam before switching to the parent's compiled reader in read subsets. A full-run resumption using the original verified chunks uses the compiled method for all seven other samples. The original [barcode diagnostic](code/barcode.py) for SRR37101544 used 100,000 read pairs while the files were still in scratch. For a new barcode check, use the same [download and MD5 function](code/public_me3.py) on that accession before it is prepared, then invoke `barcode.py SRR37101544` before splitting and removing the verified original reads. This diagnostic is separate from the main measurements.

The two original Takei tissue archives are expendable once all source records, field hashes and regional checks are complete. [The release code](code/takei_release.py) deliberately never removes the processed field or profile files. No release step is necessary to reproduce the measurements. The normal cluster profile uses the authors' H5AD and did not require transfer of the full transcriptome spot archive.

The reference and external experiments have additional steps, [including the precise sampling strategy and the paired reference measurements](conway_record.md). Repeat the stages on each complete cohort. Compare source hashes and the numerical tables, not compressed-file timestamps or binary checksums across different software releases. The original results use fixed seeds, conditional library and chromosome intervals and the analytical limitations described with each finding.

## Scope of the closeout run

Use the [closeout record](closeout.md) to identify the final analysis population before reproducing. The [first plan](logs/rebuild_plan_initial.txt) was written before several markers and the later stop decision. The section driver has been revised. This is an ordered procedure assembled from the recorded stages. It has not been executed as a fresh end-to-end run in an empty tree. Review [entry points](results/records/executions.tsv) alongside the grouped commands. The numerical checks described here distinguish re-running a calculation with earlier inputs from regenerating all those inputs.

* The 16-profile paired mapping roster supplies all source names. Reproduce the **first 13** actual sources in order. [Twelve of the thirteen](results/mask_subset_sources.tsv) form the balanced analysis, including both female P12 control–mutant pairs in the first collection. The additional P12 control is used for file verification only. The [subset calculation](code/mask_subset.py) uses fixed repeated genomic assignments and separate random whole-library draws of passing fragments. The earlier adult comparison uses all eight adults. The original P12 analysis from laboratory BAMs retains all eight P12 libraries. Only the alternate alignment sensitivity was limited.
* The paired [depleted-antigen sensitivity](code/shipman_subset.py) uses all six earlier laboratory-index files. It processes only the first three of those same selected mate sets on the unmasked index. The [verification tables](results/depletion_subset_full_verification.tsv) include every source and mate digest. Resuming a complete six-profile alternate comparison is separate work.
* The default command list excludes the conditional late H2AK119ub extension, the combined new-marker analyses using it, and the 16-library paired-reference alternatives. Their programs remain available. The reported core H2AK119ub conditions use the original versioned signal and call sets. This is essential when reconciling the [frozen 4,752-site inputs](results/rebalance/README.md) with other work.
* The [ESC preparation](code/conway_prepare.py) verifies counts without any knockout H3K27me3 comparison. The [EV-only analysis](code/conway_ev.py) uses one existing 50 kb grid and the completed balanced EV assays. Set `CONWAY_COVERAGE` to the same value for the serial `conway_reads` and `conway_test` stages. The other options for 29, 43, 49 and 61 profiles represent the earlier larger plan, outside the completed scope. The current acquisition checks are separate [production guards](logs/closeout_limits.tsv), with the corresponding [source revisions](logs/closeout_changes.txt) and [space thresholds](logs/closeout_storage.txt). The serial version never overlaps two archive preparations. Avoid using a different reference implicitly. The calibrated ESC comparisons require `CONWAY_REFERENCE=full`, set explicitly by the driver.

### Direct audit of early numerical tables

I reran nine early programs in a fresh copy of their tables under the private scratch directory, deleting the expected outputs **from that copy** before each invocation. All 48 files, including failed-fit ledgers, reproduced byte-for-byte after gzip decompression. These checks cover the original assignments and training runs whose early entry scripts had been revised. The instrumented [audit](code/record_replay.py) checks invocation, identifiers, measured code and output digests. It is intended for the historical tree with the original log names. The [gene](logs/replay_genes.log), [paired flanks](logs/replay_flanks.log), [branch and forecast](logs/replay_branches.log), and [marker training and prediction](logs/replay_training_markers.log) records include the exact commands. The associated [comparison tables](results/records/) begin with `replay_`.

Some revised files no longer have a copy at the earlier recorded checksum. The [source revision report](results/records/source_revisions_unavailable.tsv) lists the older direct entry points affected, including replaced figure layouts, failed attempts, acquisition probes and these nine quantitative reruns. The original logs and digests remain. Reproducing the numerical tables establishes agreement of the calculations. It cannot recover the text of every original script or establish that an interpretation is correct. Run [record_check.py](code/record_check.py) in the activated environment to repeat the revision, relative-target and Markdown heading checks.


## Program and command checks

The serial driver lists the final analytical method in dependency order. A checkpoint command represents a repeated invocation. A shell driver can start several separately logged programs. See the [serial plan](logs/rebuild_plan_final.txt), [all historical commands](results/records/executions.tsv) and [wrapper-aware review](code/protocol_check.py). The standalone [syntax and directory check](code/closing_verify.sh) parses Bash, Python and R files without executing an analysis. It includes a test that the Shipman source step can initialize its own output directory. Its dependencies previously included creation of this directory by a separate public metadata probe. The [original](earlier/rebuild/shipman_sources.sh) and [current](code/shipman_sources.sh) scripts differ only by that initialization. No read or measurement changed. The DiffBind software inspection steps are now explicit in the me1_design section and use the pre-existing Bioconductor installation via [dba_local.sh](code/dba_local.sh). Override DBA_PREFIX if needed. A joblib warning about the absence of a writable multiprocessing resource appeared on some Python imports. The analyses used the intended serial numerical routines.

The original [reserved-chromosome driver](logs/reserved.log) stopped with an error after encountering near-zero common support for one multivariable comparison. The revised [branch calculation](logs/holdout_branches_supported.log) recorded the unsupported fit and recovered all estimable comparisons. The [failed contrast](results/branch_holdout_support.tsv) is the context match on the adult H3K27me3 assignment. Every other reserved-chromosome command has its own execution record. The initial public adult [H3K27me3 invocation](logs/raw_adult.log) lacks a process exit, but the first original file pair reached successful alignment and a verified output before the process stopped. The [independent source audit](results/residue_recount_sources.tsv) checks that fragment digest again.

The [source audit](code/source_audit.py) reconciles the four normal cerebellar and 14 EV cell-line alignments with their own acquisition logs. Retain those logs within the corresponding study. The ESC driver separates the first read selection into a standalone step. In the exploratory run it was included in the successful [ENA check](logs/conway_selected_check.log). The serial procedure also sets the original hard-reference pilot explicitly, uses the first available CPU to test thread layouts and fixes the number of threads during the repeated full-reference steps. The actual processing used variable batch sizes and a second worker for some preparation steps. [Coverage and layout](conway_record.md) · [Read-layout test](logs/esc_capacity_check.log)

In the original tree the [historical command review](code/protocol_check.py) expects the completed execution index, the original log labels and the saved serial plan. These are audit aids, separate from the biological reproduction procedure. The [ledger](code/ledger.py) inventories the current study files and separately the retained data under work/retained/polycomb/. It excludes logs, its own generated results/records files and disposable scratch. The last closing_verify.sh call updates the derived indexes outside the logged stages so the inventory program itself does not appear to be still running. It makes no change to inputs, estimates or the checked source files.

The compact evidence tables, [technical count comparison](results/endpoint_mask_counts.tsv.gz) and [independent gene measurements](results/residue_recount_values.tsv.gz) preserve raw numbers behind the corresponding analyses. The [paired endpoint calculation](code/endpoint_mask.py) checks the observed mean only in the two-million-pair samples. [The R refit](code/endpoint_review.R) repeats the original full-depth statistical models. The [independent R marker refit](code/residue_refit.R) uses the raw BigWig reconstruction. None of these operations supplies a second animal cohort.


The [444-command inventory](results/records/final_commands.tsv) has 421 direct matches and 23 reviewed differences. The set of planned calls includes the 14 EV and four normal sample verifications, the [published worksheet and replicate check](code/normal_rows.py) and [the 8C figure](code/plot_normal_source.py). Use the original S3 workbook in work/retained/polycomb/parmar/ for the physical-row audit. The public SRA aliases beginning with an equals sign are plain metadata in these TSVs. Read them as text. The [supplement name and checksum](results/parmar_supplements.tsv) and [worksheet and comparison definitions](normal_source.md) specify the source.

The two checksum inventories are [sync.tsv](results/records/sync.tsv) for this study and [retained.tsv](results/records/retained.tsv) for work/retained/polycomb/. The exact entrypoint and its source snapshot are included in the final audit execution logs. [Interrupted scratch evidence](logs/scratch_diagnostics.txt) occupies about 123 MiB, most of it selected mate fragments from an interrupted public-input stage. The retained diagnostics are not consumed by the analysis. Earlier diagnostic pilot SAMs under work/scratch/polycomb/conway/ are regenerated by the pilot procedure. Completed ESC and normal paired-fragment profiles remain under the separate large-product paths above.

The local historical audit commands, after all data analyses have finished and the serial plan has been regenerated, are as follows. They produce their own logs or derived inventory tables. Give them new labels on a rerun.
 
```bash
source research/investigations/polycomb/code/env.sh
bash "$PC/code/closing_verify.sh" loop_path_syntax syntax
bash "$PC/code/log.sh" final_preflight "$PY" -u "$PC/code/ledger.py" preview
bash "$PC/code/log.sh" document_review "$PY" -u "$PC/code/record_check.py"
bash "$PC/code/log.sh" protocol_review "$PY" -u "$PC/code/protocol_check.py"
bash "$PC/code/log.sh" revised_records "$PY" -u "$PC/code/record_check.py"
bash "$PC/code/log.sh" revised_inventory "$PY" -u "$PC/code/ledger.py" final
bash "$PC/code/log.sh" revised_confirm "$PY" -u "$PC/code/ledger.py" verify
bash "$PC/code/closing_verify.sh" closed_jobs close
```

