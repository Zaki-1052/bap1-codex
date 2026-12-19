<!-- reviews/mixture_critique/reproduce.md -->
# Reproducing the checks

Reviewer thread `01a28c2d-e6b7-7cc0-a4d2-ad23a8fedd8d`. The [test history](plan.md) describes what was visible before each analysis. I used the dedicated Astra Python environment. [The shell file](env.sh) sources the investigator's activation script and redirects temporary files and caches to `work/scratch/mixture_critique`. The [runner](run.sh) records the command, main script hash, dates and exit status. Give new log names on a repeat. Use a clean checkout to preserve prior results. The solver invocations used CPU affinity to one available CPU, number 17 here. Substitute a permitted CPU on another machine.

## Laboratory and adult reference calculations

Required inputs are the existing [acquisition tile and compact panel files](../../investigations/acquisition/methods.md), [laboratory and pilot arrays](../../investigations/direction/reproduce.md), and [391 source nuclei](../../investigations/composition/methods.md) in the direction analysis's retained form. The original source data, discovery screens and alignment choices are shared with the investigator. No part of this review represents a new laboratory cohort. The main calculation starts from stored library percentages and depths, restoring integer numerators and checking all reconstructed percentages. I collapsed individual atlas calls independently. The verification of these inputs includes hashes, coordinates, counts, thresholds, original assignments, pools, rates and reference means. The [one floating-point threshold discrepancy](results/threshold.tsv) occurs in a window that meets neither disjoint group definition. The archived float32 screen is reproduced exactly, including this boundary window.

Run under the workspace root. The Python programs and [their logs](logs/) are together with this review. The following are the live run identifiers.

~~~bash
r=research/reviews/mixture_critique
bash "$r/run.sh" core measurements.py
bash "$r/run.sh" heldout heldout.py
taskset --cpu-list 17 bash "$r/run.sh" adversarial adversarial.py
bash "$r/run.sh" coverage coverage.py
taskset --cpu-list 17 bash "$r/run.sh" joint joint.py
bash "$r/run.sh" depth depth.py
bash "$r/run.sh" occupancy occupancy.py
~~~

* [Core](logs/core.log) verifies all four control screens and reported means. [Held-out effects](logs/heldout.log) verify the two WGBS contrasts before adding ranked subsets. [Chromosome sums](results/chromosome_sums.tsv.gz) are sufficient for conditional intervals using the specified draws.
* [Unknown profiles](logs/adversarial.log) check the linear program against analytical optima and the ratio calculation against a known case and random feasible mixtures. [Coverage](logs/coverage.log) reproduces the complete-support limits and tests alternate cell groupings. [Joint analysis](logs/joint.log) independently reproduces the two-panel LP optima before evaluating disjoint subsets.
* [Depth checks](logs/depth.log) compare every stored site-derived value and depth to the compact laboratory tile products and recover each adult and P12 pair's effects. [Rank check](logs/occupancy.log) uses the separately exported DNA changes for the opposite assignment to verify the training scores, ranks and tail membership. [Signs and magnitudes](results/rank_check.tsv) use the archived single-precision measures.

## Independent processing of the public granule-cell DNA

[Sources and interpretation](sources.md). Start from the [mm39 dyad catalog and exact mapping](../../investigations/nanopore/reproduce.md), specifically `work/scratch/nanopore/reference/chr*.npz` and `work/retained/nanopore/map/chr*.npz`, with their input manifests. Recreate the first with that investigation's coordinates stage if needed. Keep its working files under its own scratch path.

~~~bash
r=research/reviews/mixture_critique
bash "$r/run.sh" ena public.py
bash "$r/run.sh" download download.py
bash "$r/run.sh" public_methbase methbase.py
bash "$r/run.sh" probe map_tracks.py --probe chr1
bash "$r/run.sh" stage_first stage.py --through 7
bash "$r/run.sh" stage_middle stage.py --through 12
bash "$r/run.sh" stage_late stage.py --through 16
bash "$r/run.sh" mapped stage.py --collect
bash "$r/run.sh" stages laas.py
bash "$r/run.sh" verified verify.py
bash "$r/run.sh" confirmed_qc geoqc.py
bash "$r/run.sh" offsets strand_offsets.py
bash "$r/run.sh" dose substitution.py
bash "$r/run.sh" positions check_positions.py
bash "$r/run.sh" plot figure.py
~~~

The [public search](logs/ena.log) documents discovery and can be skipped to reproduce the calculations. [GEO and ENA](logs/download.log) provide original public files and sequencing metadata. [Methbase via UCSC](logs/public_methbase.log) retrieves only the two BS-only experiments, including their coverages. Its server timestamp changes between downloads. The recorded hashes refer to this retrieval. Repeat with retained data to verify the identical bytes. The command can resume after any complete chunk. The [single chromosome probe](logs/probe.log) and partial [first](logs/stage_first.log), [middle](logs/stage_middle.log) and [late](logs/stage_late.log) stages overlapped retrieval in the live analysis. They can be skipped on a rerun. The collection command handles all missing chromosomes, verifies each staged product and checks the original API response hashes against the final download manifest.

The default system trust store failed to verify UCSC's TLS certificate. The environment's certifi bundle worked without disabling verification. The Smith lab's HTTP hub and one direct track URL returned 403 to this client, and its HTTPS host refused the connection. The official UCSC track API served the published data. A slow exploratory text search on the large one-line hub JSON was interrupted with exit 130 after the structured parser identified the tracks. The browser interface sometimes presented a human check, including at NCBI. The public NCBI text metadata endpoint and UCSC API were sufficient. The bioRxiv and PMC full-text web requests and a Europe PMC request failed. I later recovered the methods in a publicly indexed copy linked in the source notes. The official sample text supplies the isolation, age, processing and chemistry descriptions used here. There was no raw FASTQ alignment by this reviewer.

## Files outside the downloadable record

The public inputs and mapping products are under `work/retained/mixture_critique/`.

* [Four unaltered GEO bigWigs](results/laas_tracks.tsv), 402,286,279 bytes total. Two ages and two derivative marks, checked for agreement with the BS-only profile. Recreate with `download.py`.
* [UCSC API responses](results/methbase_downloads.tsv), in the `ucsc/` subdirectory. These 230 files total 610,620,398 bytes. The original gzip responses preserve coordinates, values, file and track references. Recreate with `methbase.py`.
* [Mapped measurements](results/mapped_files.tsv) in `mapped/`. The mapped arrays total 137,659,754 bytes. Each chromosome has a compressed array of dyad coordinates, lift strand, tandem age labels and integer modified and total counts. The row order is the earlier exact laboratory CpG grid. The second dimension of `counts` is P7 then P21. The third is modified then total calls. Verify positive coverage and a nonzero strand before using a position. The small per-chromosome JSON sidecars track input hashes and record counts. These products are reproducible using `stage.py` and `map_tracks.py`. [Detailed QC](results/mapped_counts.tsv).
* Everything in `work/scratch/mixture_critique/` is disposable. It includes the public source search metadata, exploratory partial API responses, cache files and logs superseded by the recorded commands and definitive results.

## Independent checks on this comparison

The [collection log](logs/mapped.log) confirms every genomic dyad, strand and covered-site total. [The comparison](logs/stages.log) tests both public ages simultaneously on the laboratory grid, with and without the mature references and with other public cohorts. Its [chromosome sums](results/laas_chromosome_sums.tsv.gz) provide the data for resampling. The table uses `mature` for the number of atlas classes. In `all_known` groupings I add the P7 and P21 profiles, P12 controls, and, if `additional` is true, the two He et al. age groups and the independent nanopore mean. In `stages` I use P7, P21, P12 controls and adult controls to describe the normal range. `five100` means five to 100 calls inclusive at each public age. `n_A` and `n_B` are per-assignment minima.

A [separate implementation](verify.py) builds the atlas using the archived disjoint half matrices, finds the lab positions by coordinate instead of row index, reconstructs eligible tiles with a pandas join, recovers library assignments from the sample sheet, and checks the two public stages, seven cell classes and eight relevant DNA pools. All [272 comparisons](results/verified.tsv) agreed to within 0.000001 point. [Verification log](logs/verified.log). The [plot](logs/plot.log) checks individual pool means against the chromosome summaries. I inspected the rendered [PNG](results/profiles.png) against the [underlying values](results/plotted.tsv).

For the [author track check](geoqc.py), the first [execution](logs/qc.log) wrote both result tables but exited 1 when a printed summary attempted to average a string column. I retained the [earlier script](logs/initial_qc.py) and [checksums](logs/initial_qc_checksums.txt), then limited this operation to numeric columns and reran the full comparison. [Corrected execution](logs/confirmed_qc.log). [The separate position test](strand_offsets.py) uses all autosomal CpGs from `work/retained/atlas/dyads/coordinates.npz` and the four unaltered GEO bigWigs. [Execution](logs/offsets.log).

The corrected GEO tables matched the saved initial digests byte for byte, checked from the workspace root with `sha256sum --check research/reviews/mixture_critique/logs/initial_qc_checksums.txt`. The [chr19 FASTA recount](logs/positions.log) checks both the earlier dyad set and its genomic indexing against a separate implementation. [Calibration on A](logs/dose.log) uses one fraction equal to the measured adult effect at A divided by the measured source difference at A, then multiplies this fraction by the source difference at B. The algebra allows values above one for transparency. Such values are extrapolations, indicated in the [supplementary table](results/substitution.tsv) by the number of resamples over one. The full-panel point estimates are all below one.

[Analysis software and output inventory](results/inventory.tsv) · [Record check](logs/record_final.log). To repeat the link and script checks, run `bash "$r/run.sh" record_repeat check_record.py` after all substantive stages and use log names that preserve the original runs.

The [initial record check](logs/record.log) tried to check the new inventory link before writing that file. The [initial script](logs/initial_record.py) and error are retained. I reordered these operations before the final pass. The recorded `qc.log` exception is the corrected GEO summary issue above.
