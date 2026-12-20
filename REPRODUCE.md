<!-- research/REPRODUCE.md -->
# Reproducing the investigation

## Phase 2 starting points

Use the [current reproduction guide](synthesis/README.md) for the new synthesis, gene viewer and four-page brief. To check the science locally, start in a separate copy of the downloaded research folder. Specify a writable scratch path with TMPDIR for the last command.

~~~bash
python -B synthesis/code/verify.py
python -B synthesis/code/verify_mutant.py
python -B synthesis/code/verify_chemistry.py
python -B synthesis/code/replay_scale.py --viewer
~~~

The last command also recomputes the reviewer’s tests. [Scale, gene and Hi-C stages](investigations/gene_contacts/scale_methods.md) · [Contact extraction](investigations/gene_contacts/methods.md) · [Regional and regulatory work](investigations/discordance/reproduce.md) · [Paper sources and 2E rerun](synthesis/hic/README.md). The first investigation’s verification below has different entry points.

## Start with the downloaded results

**To verify the headline DNA results**, open a terminal in the downloaded `research` folder. With the packages in the [read-only check](verification/README.md), run the following.

~~~bash
python -B verification/check.py
~~~

The program decodes the original two targeted archives, checks library pairing and the underlying sequence design, reconstructs the developmental region selections and recalculates **174 estimates and their intervals** with fixed matching weights, plus the overall sequence results. I [tested this in a new directory](logs/isolated_verification.log) with just the program and [17 inputs](verification/inputs.sha256). It also rejected a deliberately incorrect EM sample assignment in that temporary copy. It does not regenerate genomic alignments, the sequence lookup or matching weights.

**To check the corrections** with the same environment, run `python -B verification/report_tables.py`. The [recount](verification/README.md#recount-the-corrections-and-secondary-results) uses the measured pool counts, p values, assignments and model results in the downloaded directory. The [locus files](verification/README.md#inspect-the-exact-regions) preserve the exact windows, weights and common CpGs in plain-text formats. Reconstructing the plotted estimates from those exports and the binary archives [recovered all 16 estimates and their genomic intervals](logs/verify_region_tables.log).

**To examine a claim**, start with [the scientific report](FINDINGS.md) or [the corrections](reviews/final/README.md). Each section links the study report, figures and data. The [question register](memory/hypotheses.md) records what had already been seen, the unsuccessful tests and the order of later predictions. The [reproduction inputs](manifests/inputs.tsv) and [large products kept separately](manifests/retained_files.tsv) are inventories, with source checksums in the studies and run logs. The [grant scope](manifests/grant_scope.md) distinguishes proposed experiments, delivered measurements and uncertain pilot material.

## Later Hi-C paper changes

For the separate [Hi-C review](paper/README.md), use the [reproduction and migration notes](paper/reproduce.md). A late rename to `edger_differential/loops_edger` changed laboratory paths. The [tested research patch](paper/current_paths.patch) is for a separate reproduction copy on the renamed tree. Apply it first for earlier Hi-C entry points. [Post-rename replay](logs/paper_paths_verified.log) · [Full-width peak controls](memory/fullpeaks.md). The earlier [clean archive test](logs/revision_export.log) used the original scientific snapshot `31e0af6` before this additional work.

## Rebuilding from laboratory or public inputs

The unit of reproduction is the individual study. The starting point for a result might be an original pair of FASTQs, a public signal track, a processed count archive supplied by the lab, or a documented prior study output. The table below is in approximate dependency order. Some later sensitivity checks reuse files from other rows. Each linked procedure gives the actual stage-specific commands, version-specific inputs and any branches. The full study collection is not a single tested serial pipeline.

Use a separate copy of the research tree for output. The original directory can be read in place. Scripts can update figures or tables, stop at an existing destination or validate a prior receipt and reuse the result. Do not mix a receipt from one run with data from a different run. On a fresh system start the relevant output folders without old completion records, following that study's guide. Preserve downloaded inputs such as the targeted ZIPs and original data tables.

~~~bash
# From the parent of research, work and repos
source research/code/activate.sh
mkdir -p "$WORK"/{scratch,cache,reference_data,retained,downloads}
"$PY" --version
"$MARINER/bin/Rscript" --vanilla -e 'print(.libPaths())'
~~~

For a different layout set `ASTRA_ROOT`, `RESEARCH`, `REPOS`, `WORK`, `PY` and `MARINER` before [activation](code/activate.sh). Set `LAB_PLOTS`, `LAB_NORM`, `LAB_2` or `LAB_RS` for compatible copies where supported. Some historical sample sheets and study-specific programs contain absolute EC2 paths. Review their input manifests and path options before relocation. The large lab datasets are read-only and are outside this download. A material difference between an original input and a newer export requires an explicit new run.

| Result | What to rebuild and where |
|---|---|
| Cohorts, mm10, coverage and assay alignment | [Cohorts](investigations/cohorts/README.md) · [Shared preparation](code/core/README.md) · [Reference differences](investigations/masking/README.md) · [Missing CGs](investigations/evoc_support/impact.md) · [pUC19 controls](investigations/assay_qc/README.md) |
| Early and adult DNA counts | [Historical interval analysis](investigations/spatial/methods.md) · [P12 model recovery](investigations/assay_model/methods.md) · [Adult source release](investigations/counts/versions.md) · [Integer counts](investigations/counts/methods.md) · [Revised gene and peak tests](reviews/final/coordinates/README.md) |
| Genotype chromatin and independent references | [Read processing](investigations/fragments/README.md) · [H2A.Z](investigations/variant/README.md) · [Polycomb stages and external controls](investigations/polycomb/reproduction.md) · [Multiple indexes and landmarks](investigations/masking/paired.md) |
| RNA | [Cohort, workbooks, exon counts and quantification](investigations/rna/REPORT.md#7-reproducing-the-completed-work) · [Equal sample sizes](reviews/final/rna/README.md) · [External 44-library comparison](investigations/perturbation_rna/REPRODUCE.md) · [RNA cell markers](investigations/rna/COMPOSITION.md) · [Eomes](investigations/cell_identity/methods.md) |
| Hi-C and regional measurements | [Contacts and chromosome holdouts](investigations/contacts/README.md) · [Hi-C workflow](investigations/contacts/reproduce.sh) · [Independent normal maps](investigations/architecture/reproduce.md) · [Enhancer-rich regions](investigations/nuclear/reproduction.md) · [Sorted-cell controls](investigations/nuclear/history_methods.md) |
| Developmental and positional controls | [Early and late activity](investigations/development/methods.md) · [Granule states](investigations/lineage/methods.md) · [Exact CpG comparisons](investigations/dyads/methods.md) · [Collection tests](investigations/specificity/README.md) · [Asymmetries](investigations/asymmetry/README.md) · [Gene transitions](investigations/progression/methods.md) |
| H2AK119ub, RING1B and normal DNA | [Joint gains](investigations/ring_dna/methods.md) · [Low modification](investigations/valleys/methods.md) · [Genome-wide age screen, calibration and 61 chromatin profiles](investigations/acquisition/reproduce.md) · [Matching](investigations/regulatory_dna/methods.md) · [Different library sets](investigations/regulatory_dna/replication.md) · [Location](investigations/regulatory_dna/geography.md) · [Raw H2AK119ub](investigations/masking/ubiquitin.md) |
| Sequence, strands and timing | [Biochemical lookup and assay controls](investigations/sequence/reproduce.md) · [WGBS and TAB](investigations/direction/reproduce.md) · [Frozen target selection](investigations/direction/select_targets.py) · [Adult EM-seq](investigations/em_strands/reproduce.md) · [Two-age evoC](investigations/evoc_strands/methods.md) · [Kinetic model](investigations/kinetics/README.md) |
| External chemistry | [Cerebellar Dnmt3a](investigations/cerebellar_dnmt/methods.md) · [Cortical Dnmt3a](investigations/direction/cortex.md) · [Gu technical assessment](investigations/sequence/gu_results.md) · [NSD1](investigations/nsd_check/methods.md) · [Nanopore](investigations/nanopore/reproduce.md) · [Purkinje TET](investigations/tet_reference/reproduce.md) · [Granule BS and OxBS](investigations/granule_dna/methods.md) |
| Cell mixture and biological sensitivity | [Mature cell references](investigations/composition/methods.md) · [Alternative ATAC profiles](investigations/state_mixture/reproduce.md) · [External DNA references](reviews/mixture_critique/reproduce.md) · [Pool omissions](reviews/integrated/assessment.md) · [Label exchanges and calibration refitting](reviews/final/dna.md) |
| Joint molecular responses | [Within-gene DNA](investigations/inside_genes/README.md) · [Local RNA](investigations/local_rna/methods.md) · [Long genes, introns and junctions](investigations/long_genes/reproduce.md) · [Three histone marks](investigations/polycomb/residue.md) · [DNA and four mark groups](investigations/four_dna/methods.md) · [MeCP2-GST](investigations/noncg/METHODS.md) |
| Recalculate the corrections | [Hi-C panels](reviews/audit_contacts/reproduce.md) · [Loop selection](reviews/audit_contacts/loops/reproduction.md) · [Histone sources](reviews/histone_overlap/reproduce.md) · [Recounting at all developmental peaks](reviews/final/histone/README.md) · [Placement tests](reviews/final/histone/placements.md) · [Methylation code](reviews/audit_methylation/reproduce.md) · [Genic GST](reviews/final/gst.md) |

**For the two main figures**, the DNA comparison uses the shared counts, chromatin and age screens, then `screen.py gain quadratic` and `match.py gain quadratic main` under `investigations/regulatory_dna`. The [matched-region figure](investigations/regulatory_dna/figure.py) also requires the [one-to-one match audit](reviews/match_audit/methods.md). The strand study uses the same screen, the original panel and externally derived sequence differences. The [two Zarr records](investigations/evoc_strands/source.md) and [EM-seq request](investigations/direction/external_check/README.md) identify the extraction inputs. The two full data stores remain on Expanse. The returned selected counts are already in this project. Recompute the [paired comparison](reviews/audit_primary/methods.md) after both studies. See [the read-only check](verification/README.md) for verification using the distributed data alone.

## Software and execution records

The private [initial package list](environments/astra-initial.txt), [final Python inventories](environments/verified/), [packed environment records](environments/mariner_env-packed/), [segmentation setup](environments/segmentation.sh) and [version checks](logs/analysis_versions_all.log) specify the actual environment. A rerun should use the analytical environment for the particular stage. Do not install software into shared lab environments.

* General Python was 3.12.16. A separate 3.12.16 [Zarr environment](environments/verified/evoc_strands.txt) used NumPy 1.26.4 and Zarr 2.18.7 for the extraction tests. Initial setup scripts are separate from analysis. The private mariner prefix had its own [Python packages](environments/verified/mariner_env.txt).
* In private R 4.4.2, `mariner` 1.9.1, `edgeR` 4.4.0 and mm10 BSgenome 1.4.3 came from `$MARINER/lib/R/library`. [Exact libraries](environments/verified/active_R.tsv). MethylSeekR 1.46.0 used the [separate segmentation library](environments/verified/segmentation_R.tsv).
* The RNA models used [cleave](environments/verified/cleave_R.tsv) with R 4.5.3, DESeq2 1.50.2 and tximport 1.38.2. The archived 3 × 3 loop refits use [diffHiC](environments/verified/diffHiC_R.tsv) with edgeR 4.8.2. [R_env](environments/verified/R_env_R.tsv) and [R_pg](environments/verified/R_pg_R.tsv) were used in the historical overlap audit. The [first inventory](logs/analysis_versions.log) looked for DESeq2 in the wrong prefix. I corrected [the inventory program](environments/current.sh) to record each environment separately. The actual RNA models already used cleave.
* [Main logs](logs/) record invocations, source hashes and exits. The [logging wrapper](code/logrun.sh) requires a new label per run. Delegated studies keep logs and manifests alongside their code. Earlier errors and interrupted jobs remain visible. Use the successful run specified by the study. Exit 143 indicates interruption. It cannot establish that a dataset is complete.

## Offline reading

[Review.pdf](Review.pdf) is a printable two-page summary. It incorporates the verified vector figure and the manuscript audit. To rebuild it in a separate output copy, first regenerate [the figure](verification/README.md) as needed, then run `python -B verification/brief.py` from the research folder with PyMuPDF 1.26.0 and Matplotlib 3.11.2. [Source](verification/brief.py) · [Final output check](logs/brief_final.log). The [first](logs/brief_test.log) and [second](logs/brief_font.log) attempts caught a font path type and a heading wider than its margin. I inspected both rendered pages after fixing them.

Open [Review.html](Review.html) in the project directory. The reader uses local files. Keep the relative directory structure when copying it. The Markdown reports are the source text, and opening them directly works without the reader. Use the [reader generator](code/review/reader.py) with the private mariner Python and Markdown-it-py 4.0.0 after editing the source pages. From the workspace root after activation run `"$MARINER/bin/python" -B research/code/review/reader.py`.

The [reader test](code/review/reader_test.py) checks every internal page and section link, local file or directory and inline image size. It exercises browsing, search, section scrolling and mobile navigation in a scratch copy with Firefox at 1,280 and 390 pixels. After activation from the workspace root the command is `"$PY" -Bu research/code/review/reader_test.py`. It requires Firefox and Pillow. The test copy omits graphics and reserves their real dimensions. I also viewed the original with images. [Browser check](logs/browser_test.log). The headless environment logs graphics and shutdown warnings. Both navigation tests passed.

## Verification and limits

[Source audit](reviews/final/README.md#what-i-changed-in-the-astra-analysis) · [Input identities](reviews/final/source_integrity.tsv) · [Polycomb execution ledger](investigations/polycomb/results/records/executions.tsv) · [Saved command plan](investigations/polycomb/results/records/final_commands.tsv) · [Review history](memory/delegates.md).

The source check covered 849 records from 23 manifests. Twelve files moved with identical content. The five content changes all concern a corrected lab export for Hi-C 4G. The prior labels were reversed. Use the [current paths and hashes](reviews/audit_contacts/live/verified.tsv). The analytical record includes earlier versions to trace this change. Original input checks and independent implementations are linked beside each major result. I did not rerun every historical exploratory script or attempt one cold start of the entire project. The [42 unavailable historical program revisions](investigations/polycomb/results/records/source_revisions_unavailable.tsv) concern earlier Polycomb work. The final code, execution records, corrections and [selected successful replays](investigations/polycomb/closeout.md) are preserved. The [scientific report](FINDINGS.md) states which results rely on a common set of mice and which evidence comes from other tissue, genotype, protocol or laboratory.
