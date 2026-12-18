<!-- investigations/architecture/reproduce.md -->
# Reproduction and artifact index

Use the lab's project layout, [common paths](../../code/activate.sh), the [core preparation](../../code/core/README.md) and a fresh output tree. Run from the directory containing research, repos and work. The scripts write small results in this investigation and use work/{retained,scratch}/architecture. Run the script with Bash. No external uploads are needed. The unisex pairs file requires about 29.5 GB of **network transfer**, streamed without keeping it in full on disk. Six Goodman files are queried at the necessary resolutions over HTTPS. There is no need to download whole .hic archives.

## Prerequisites and samples

- Read [source references](literature.md) and [input checksums](results/inputs.tsv). Paths are relative to the workspace root. The [working inventory](results/retained.tsv) is relative to work/retained/architecture. The [review hashes](results/hashes.tsv) are relative to this directory. The latter excludes itself and its final verification log.
- The read-only lab maps are the twelve 100 kb Coolers identified by [the trans input inventory](../contacts/results/trans_files.tsv). LAB_RS defaults to /data2/rs_256. The [5 kb parents](../contacts/results/map_files.tsv) underlie the retained arrays. Follow [contact reproduction](../contacts/reproduce.sh) including raw_maps, development, trans replicates, band25 raw and ice, multi25 and RNA. Supply the shared [core](../../code/core/README.md) 16-library autosomal CG arrays under work/retained/cg and the [laboratory RNA reconstruction](../rna/REPORT.md) under investigations/rna/tables. Checksums identify the exact inputs. Paths include the primary [evoC](../../manifests/evoc_samples.tsv) and [chromatin manifests](../../manifests/chromatin_tracks.tsv). The masks, band arrays and assay data originate in those workflows.
- Under work/downloads/nuclear supply [the Tan color2 archive](../nuclear/results/external_dip.tsv) and [NIHMS1985639 Tables S2, S4 and S6](../nuclear/results/supplements_files.tsv). Under work/retained/development/purkinje supply the four [wild-type P7 and adult BigWigs](../development/results/purkinje_files.tsv) from [the existing extraction](../development/code/unpack_pc.py). The stages below retrieve other public inputs. Only the primary Python environment, gcc and the dedicated mariner_env Python for hic-straw are needed. No shared installation is modified. Versions are recorded in [environment log](logs/finalize_names_manifest.log), [compiler log](logs/stream.log) and [hic-straw log](logs/chd4.log).

## Commands

[reproduce.sh](reproduce.sh) gives the analysis order for a clean run. The code and thresholds in this directory generate the reported tables. Numerical precision may vary slightly with libraries and platforms.

```bash
bash research/investigations/architecture/reproduce.sh
```

To run individual stages use [stage.sh](code/stage.sh), which records commands and exit status. The following are examples for existing prerequisite trees.

```bash
source research/investigations/architecture/code/start.sh
bash "$A/code/stage.sh" 'profiles reference lab' maturation
bash "$A/code/stage.sh" 'omics summaries run examples' 'range_test lab' conditional matching regions retention
bash "$A/code/stage.sh" windows boundary audit_s6 recover_s6 boundary_checks
```

In the live run I executed the same substantive commands in a different order, allowing the long network stages to overlap local CPU work. For clarity these are the direct invocations that used separate log names.

```bash
source research/investigations/architecture/code/start.sh
bash "$A/code/public.sh" > "$A/logs/public.log" 2>&1
bash "$A/code/granule.sh" > "$A/logs/granule.log" 2>&1
bash "$A/code/stream.sh" > "$A/logs/stream.log" 2>&1
nice -n 5 "$PY" -u "$A/code/ingest.py" public lab > "$A/logs/ingest.log" 2>&1
nice -n 10 bash "$A/code/chd4.sh" > "$A/logs/chd4.log" 2>&1
```

The logs that predate stage.sh do not include a wrapper status line. The [test history](checkpoint.md) records the outcome. The profile-only run of alternatives.py preceded the final run including edges. Both workflows have the same profile calculation.

**Cache rule.** verify_range.py and chd4.py can reuse files in the scratch tree. Reuse only when inputs and code have not changed. A clean rerun is preferable when modifying methods. The files under work/retained/architecture include twelve packed raw and balanced lab matrices, six Goodman matrices, published and recalculated per-cell values, pooled Tan matrices, a compact Table S6 and the reference documents and tables. Exploratory downloaded listings, public metadata and range checks in that inventory are not analysis dependencies. The scratch tree contains the compiled parser, temporary library-level validation arrays and blocks of public contact data recoverable via the corresponding scripts.

## Output guide

- [Methods](methods.md) specifies axes, tests, group labels, denominators, and sampling assumptions. In tables spanning multiple assays, early labels correspond to P13 Hi-C, P12 DNA and chromatin and the early RNA release. Group orders in matrices are documented there. `controlAge` and `mutAge` are adult minus early. `interaction` is the difference of those age effects, mutant minus control. `mean_age` averages the two age effects. Missing data are explicit.
- [Maturation](results/projections.tsv), [profile slopes per library](results/library_projections.tsv), [age and class axes](results/axis_correlations.tsv), [range ratios](results/range_values.tsv.gz), [independent 100 kb checks](results/recheck.tsv), [TSS and gene examples](results/wide_examples.tsv), [molecular models](results/omics_effects.tsv), [sample-level molecular scores](results/omics_projections.tsv), [individual assignments of the original switch analysis](results/switch_folds.tsv) and [chronological tests](results/epoch_difference.tsv). Unprefixed P13 fields in the wide example source refer to the actual Hi-C labels. The full example table supplements a first table limited by the strict primary eligibility mask.
- [Matched design](results/matched.tsv.gz), [original matching code](code/matching.py), [donor transfer](code/reselect.py), [sample-level and spatial effects](results/arms.tsv), [region-specific DNA measurements](results/sites.tsv.gz), [external sorted granule](results/sorted_granule_regions.tsv) and [Purkinje summaries](results/purkinje_regions.tsv). The gene table is [here](results/genes.tsv.gz).
- [Boundary analysis](boundary.md) distinguishes raw and inferred count assignments. The initial comparison using Table S6 as printed is preserved solely for diagnosis. The rebinding script does not overwrite any external material. [Figure programs](code/plots.py) and [diagnostic plot](code/audit_plot.py).
- [Partner tests](contacts.md) link the pair contrasts and exposure checks. Packed contact arrays store the lower triangle including the diagonal in deterministic row-major order. Use [common.py](code/common.py) for coordinates. [contact.py](code/contact.py) reconstructs a full symmetric array and defines edge ordering. The compressed gram tables in results hold per-chromosome-pair cross-products, sample labels and location keys, sufficient to recompute projection and alternative-model results. Each array includes a final column representing an intercept.

## Failures and scope

[First DNA run](logs/omics_initial.log) correctly stopped for missing dyad coverage in a megabase. The subsequent [coverage check](logs/check_region.log) explains the explicit missing bin. [Initial windows run](logs/windows_initial.log) encountered the two-row S2 header, corrected after inspecting the worksheet. [Fine-grid interruption](logs/verify_range_partial.log) was resumed from completed library files. The two initial ancillary boundary diagnostics stopped on a [column name](logs/boundary_checks_initial.log) and a [shadowed identifier](logs/boundary_checks_shadow.log). Reruns succeeded. A hic2cool import test in the mariner environment failed on h5py linkage. The directly tested [hic-straw interface](logs/straw_import.log) worked and supplied the external data. Joblib reported read-only shared-memory support and used serial operation, which this analysis intended. Pandas fragmentation warnings concern adding output columns iteratively and do not change their values. I inspected the rendered plots, including the updated bulk sample labeling.

## Additional history and checks

The initial [unisex stream](logs/stream_initial.log) completed checksum calculation but stopped before materializing results because I expected the same number of files as in the per-cell archive. The [initial script](logs/stream_initial.py.txt) is retained for diagnosis. The repeated stream recorded every filename and separately verified all 6,005 passing IDs. The four extra files were independent whole-tissue comparisons. They are outside the single-cell analysis. Both runs produced the same SHA-256. Reproduction requires just the second version. The final code uses a three-chunk read-ahead and writes a checkpoint every 1,200 passing cells. [stream_check.py](code/stream_check.py) was an optional diagnostic on the first such checkpoint. The final checkpoint supersedes it. This is an audit and recovery aid, not a random-access restart index.

The [GSE138822 DNaseI supplemental file](logs/granule.log) was retrieved after the initial two granule references, with the same curl invocation now appended to the download script. [First decile sensitivity](logs/deciles_initial.log) stopped when deleting a chromosome because the bootstrap initially assumed 19 chromosomes. It now uses those actually present. [The final plot](figures/range.png) has additional space between the subtitle and upper panels. Tables pooled across different assay ages receive the common label early during finalization. The recorded inputs, auxiliary downloads and outcome hashes distinguish the runs and files used in these tests.
The first link checker attempted to check its own manifest before writing it. The finalizer now writes the manifest first. See [initial check](logs/verify_initial.log) and [final check](logs/verify.log).
