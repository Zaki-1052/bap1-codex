<!-- research/investigations/perturbation_rna/REPRODUCE.md -->
# Reproducing this investigation

Run from /data2/codex on EC2 (or set ASTRA_ROOT, RESEARCH, WORK for a relocated workspace). All original laboratory reference files and shared environments are read-only.

    source research/code/activate.sh
    study="$RESEARCH/investigations/perturbation_rna"
    export TMPDIR="$WORK/scratch/perturbation_rna"
    export XDG_CACHE_HOME="$TMPDIR/cache"
    export MPLCONFIGDIR="$TMPDIR/mpl"
    # Optional resilient decoding, used for resumed raw batches after actual execution interruptions.
    export PERTURBATION_RNA_DECODE=legacy_chunks
    mkdir -p "$TMPDIR" "$WORK/downloads/perturbation_rna" "$WORK/retained/perturbation_rna"

The Bap1 source effect tables and sample metadata are in the sibling [RNA investigation](../rna/), and the original Zhao transcript and GEO inventory tables in [nuclear](../nuclear/). The source publisher workbook is stored under work/downloads/nuclear/41556_2026_2043_MOESM3_ESM.xlsx with a documented checksum in [nature_files.tsv](../nuclear/results/nature_files.tsv). The Minto supplementary workbook is at work/downloads/literature/12915_2024_1989_MOESM5_ESM.xlsx, with original URL and checksum in [minto_workbooks.tsv](../development/results/minto_workbooks.tsv).

    "$PY" "$study/selected.py"
    "$PY" "$study/sample_scores.py"
    "$PY" "$study/published_normal.py"
    curl --fail --location --output "$WORK/downloads/perturbation_rna/gencode.vM11.annotation.gtf.gz" https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M11/gencode.vM11.annotation.gtf.gz
    "$PY" "$study/verify_crosswalk.py"
    "$PY" "$study/parent_id_sensitivity.py"
    for version in verified strict parent_id; do
      "$PY" "$study/sample_scores.py" --suffix "$version"
    done

For Sepp et al. normal expression, the public curated asset is https://datasets.cellxgene.cziscience.com/6510dc91-f5ff-42e9-af54-473f726b1206.h5ad, SHA256 5b0ce6dec97e3c45deb36205000df564ce0c13c22fe35529309ea2723b76199b. The CELLxGENE collection metadata are saved in [sepp_cellxgene.json](results/sepp_cellxgene.json). The H5AD is retained under work/downloads/perturbation_rna/sepp_mouse.h5ad.

    "$PY" "$study/sepp_reference.py"
    conda run --no-capture-output --prefix "$MARINER" Rscript "$study/fit_sepp.R" "$study"
    "$PY" "$study/sepp_specificity.py"
    "$PY" "$study/sepp_wide.py"
    "$PY" "$study/normal_links.py"
    "$PY" "$study/normal_scores.py"
    "$PY" "$study/specificity_adjustment.py"
    for version in verified strict parent_id; do
      "$PY" "$study/specificity_adjustment.py" --suffix "$version"
    done
    "$PY" "$study/etv1_candidates.py"
    "$PY" "$study/zic_comparison.py"
    "$PY" "$study/zic_adjustment.py"
    "$PY" "$study/plot_summary.py"

The raw reprocessing is checkpointed by accession. Preserve results/star/<SRR>/complete.json and the files named in it. Each accession takes several minutes after downloading. The existing lab STAR reference is /data2/rs_256/rnaseq/mouse/index. Run --max-new 6 and restart on completion if executing in shorter batches. The --route sra uses the public normalized SRA objects after validating archive metadata. Every finished accession has its own log and retains STAR gene counts, splice junction table, complete raw alignment logs and per-library base/strand QC. Temporary verified raw reads are removed upon successful completion.

    "$PY" "$study/metadata.py"
    "$PY" "$study/background_manifest.py"
    g++ -O3 -std=c++17 -Wall -Wextra -pedantic "$study/split_spots.cpp" -o "$WORK/retained/perturbation_rna/split_spots"
    "$PY" "$study/coverage_intervals.py"
    "$PY" "$study/body_annotation.py"
    # FANS: includes reverse-stranded whole gene bodies and the exact parent intronic-decile counter.
    "$PY" "$study/align_body.py" --threads 5
    "$PY" "$study/align.py" --threads 5 --route sra --assay TRAP_KD
    "$PY" "$study/align.py" --threads 5 --route sra --assay TRAP_CD1
    "$PY" "$study/align.py" --threads 5 --route sra --assay TRAP_background
    "$PY" "$study/assemble_counts.py"
    "$PY" "$study/assemble_body.py"
    # Confirm explicit public_contrast_membership.tsv against fingerprint and metadata.
    conda run --no-capture-output --prefix "$MARINER" Rscript "$study/fit_public.R" "$study"
    conda run --no-capture-output --prefix "$MARINER" Rscript "$study/fit_public.R" "$study" all body
    conda run --no-capture-output --prefix "$MARINER" Rscript "$study/fit_public.R" "$study" all introns
    "$PY" "$study/body_gradients.py"
    "$PY" "$study/full_effects.py" --measure exon
    "$PY" "$study/full_effects.py" --measure body
    "$PY" "$study/full_effects.py" --measure introns

Aggregate FANS RNA coverage is independently generated with the exact GTF exon union and interval definitions using the existing M10 GTF path. The published bigWigs are recovered and deleted one at a time after integrity checks and exact feature quantification. Each output has a source URL and SHA256 under results/coverage/.

    "$PY" "$study/coverage_intervals.py"
    "$PY" "$study/coverage_tracks.py" --assay FANS
    "$PY" "$study/coverage_contrasts.py"

    "$PY" "$study/aggregate_summary.py"
    "$PY" "$study/gradient_expression_link.py"
    "$PY" "$study/length_matched.py"

The independent same-definition intronic count requires the parent investigator's exact program and SAF in work/retained/long_genes/. The source and preparation are documented in the sibling [long-gene investigation](../long_genes/), with binary and SAF checksums in [input_checksums.tsv](results/input_checksums.tsv). Further raw gene-level associations will be added once reprocessing is complete.

The staged controllers can resume after interruption, using the per-accession validation markers and preserving provisional and confirmed membership.

    "$PY" "$study/run_fans_stages.py" --threads 5 --batch-size 6
    "$PY" "$study/run_trap_stages.py" --threads 5 --batch-size 6

The continuous RNA/chromatin comparison reuses the parent long-gene investigation's original per-library assay implementation and retained contact matrices. Complete its [reproduction procedure](../long_genes/reproduce.md) first. The input hashes and exact coverage comparisons are listed in [continuous_chromatin_input_checksums.tsv](results/continuous_chromatin_input_checksums.tsv). The following commands regenerate the complete joint tables, biological library scores, disjoint-control rotations and figures.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    "$PY" "$study/continuous_chromatin.py"
    "$PY" "$study/plot_continuous_chromatin.py"

Read the [full interpretation](CONTINUOUS_CHROMATIN.md). The random seeds and chromosome-resampling or library-rotation counts are fixed in the script. The same script checks the parent's archived per-gene Bap1 responses against the reconstructed per-library measurements.

The first 6+6 provisional Etv1 stage also has a matched raw/pooled RNA model, original-replicate-number QC and sensitivity, and exact intronic-response conditioning. Reproduce these immediately after the provisional stage, before confirmed FANS analysis replaces the current stage membership and common-gradient matrices.

    "$PY" "$study/nominal_pair_qc.py"
    for measure in exon body introns; do
      conda run --no-capture-output --prefix "$MARINER" Rscript "$study/fit_public.R" "$study" etv1_provisional "$measure" nominal_block
    done
    "$PY" "$study/nominal_block_agreement.py" --panel etv1_provisional
    "$PY" "$study/provisional_etv1.py" --include-nominal-block
    "$PY" "$study/adjust_exact_intronic.py"
    "$PY" "$study/snapshot_stage.py" fans_provisional

The [provisional report](PROVISIONAL_ETV1.md) describes the results. The nominal-block design uses original replicate numbering as a technical-block sensitivity and retains the independent-group model as primary. The [snapshot](results/stages/fans_provisional/) preserves stage-specific summary digests. To avoid long tool-session interruptions, optional bounded invocations of the stage controllers can stop safely after each batch (e.g. `--batch-size 2 --max-batches 1`), after which a new invocation resumes from per-accession and fit checkpoints.

With the later authorized 8-core/18-GiB scratch allocation, I used pipelined source decoding while keeping one STAR worker. The per-accession inputs and scientific processing are unchanged. This bounded command verifies one next public archive and its reads concurrently with the current alignment, under a hard total eight-CPU affinity. It can retain one prefetched accession after the bounded batch, ready for the next invocation. The pipeline checks combined scratch estimates and global free space before overlapping. Repeat until all libraries complete.

    "$PY" "$study/run_fans_stages.py" --threads 5 --pipeline-cores 8 --batch-size 4 --max-batches 1
    "$PY" "$study/run_trap_stages.py" --threads 5 --pipeline-cores 8 --batch-size 4 --max-batches 1

Separate worker logs include source archive and decoded-read verification, per-accession output markers, command outcomes and maximum process RSS from GNU time where profiling is enabled.

Control membership changed materially after all twelve candidate FANS controls were available. The confirmed FANS controller runs the independent pooled-coverage subset reconstruction before `build_contrasts.py`.

    "$PY" "$study/control_panel_identification.py"
    "$PY" "$study/build_contrasts.py" --confirm etv1 top1_2b

The [control identity report](CONTROL_IDENTITY.md) describes the two shared controls and the exhaustive source-mixture evidence. `shared_control_difference.py` calculates a direct comparison of external library score contrasts with exact cancellation of equal-weight shared controls. `power_sensitivity.py` reuses the same thinned count vector for each shared physical library in a given iteration. These are part of the primary FANS/Brd4 comparison implementation.

The completed FANS result also includes the cross-assay exact-position control decomposition, a figure displaying reused and unique controls, and common-gene raw-response robustness outside the original selected panels.

    "$PY" "$study/gradient_control_decomposition.py"
    "$PY" "$study/plot_fans_gradient.py"
    for measure in exon body introns; do
      "$PY" "$study/raw_joint_robustness.py" --measure "$measure"
    done
    "$PY" "$study/snapshot_stage.py" fans_confirmed

Read the [complete FANS report](CONFIRMED_FANS.md). The subsequent core TRAP controller reruns `raw_joint_robustness.py` on the three-perturbation exon common population, after which the confirmed FANS-only versions remain in its stage snapshot. The later raw normal sync-TRAP model also runs the robustness script with `--include-trap-development`.

After the completed 18-library core Brd4 TRAP and confirmed FANS models, the following commands regenerate the count-only core robustness, Eomes index data, figures and raw cross-modal replication without retrieving new sequencing libraries.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    "$PY" "$study/core_pooled_normal.py"
    "$PY" "$study/raw_joint_robustness.py" --measure exon
    "$PY" "$study/power_sensitivity.py"
    "$PY" "$study/core_library_sensitivity.py"
    "$PY" "$study/eomes_core.py"
    "$PY" "$study/plot_core_rna.py"
    "$PY" "$study/continuous_chromatin.py" --raw
    "$PY" "$study/snapshot_stage.py" TRAP_KD

See [CORE_BRD4.md](CORE_BRD4.md) and [EOMES_CORE.md](EOMES_CORE.md) for the complete core assessment and compact data index. The original and raw cross-modal [input checksums](results/continuous_chromatin_input_checksums_raw.tsv) establish the linked parent data versions. No further mapping is currently authorized for execution after the completed core assessment. [REFERENCE_PLAN.md](REFERENCE_PLAN.md) records the deferred targeted d8 specificity test and its resource estimate.
