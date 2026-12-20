<!-- investigations/long_genes/reproduce.md -->
# Reproducing the comparison

Run inside the workspace with the [common setup](../../code/core/README.md). The starting data are the [RNA reconstruction](../rna/REPORT.md), [published transcript lists](../nuclear/README.md), [aggregated normal expression and vM11 checks](../perturbation_rna/checkpoint.md), [Hi-C bin sums](../nuclear/reproduction.md) and core 1 kb genome tiles. Raw intronic counts use the same adult STAR BAMs as the targeted RNA analysis. The assigned 25 kb follow-up requires those individual contact files to be complete. Reruns of the 100 kb analyses are independent of 25 kb in the lab cohorts. Both require the four public 25 kb maps. All scripts source the shared paths via environment variables. Examples use the script itself. The [log helper](../../code/logrun.sh) captures each executed command with a fresh log label.

~~~bash
source research/code/activate.sh
g="$RESEARCH/investigations/long_genes"
mkdir -p "$WORK/retained/long_genes" "$WORK/scratch/long_genes" "$g/results"
export JOBLIB_MULTIPROCESSING=0
"$PY" "$g/regions_long.py" setup
"$PY" "$g/regions_long.py" lab
"$PY" "$g/regions_long.py" external
"$PY" "$g/contact_measure.py" public_unmasked
tag=lab100
"$PY" "$g/contact_measure.py" "$tag"
"$PY" "$g/evidence.py" "$tag"
"$PY" "$g/signatures.py" "$tag"
"$PY" "$g/balance_split.py" "$tag"
"$PY" "$g/forecast.py" "$tag" ridge mean control DESeq2 state independent expressed
"$PY" "$g/forecast.py" "$tag" trees mean
"$PY" "$g/introns.py" build
"$PY" "$g/introns.py" sense --threads 2
"$PY" "$g/introns.py" opposite --threads 2
"$PY" "$g/mellen_data.py"
"$PY" "$g/mellen_supplements.py"
"$PY" "$g/reference.py"
~~~

[Genes](../../logs/long_setup.log) · [Tiled chromatin](../../logs/long_signals.log) · [External signal](../../logs/long_external.log) · [Lab contact totals](../../logs/long_100.log) · [Public totals](../../logs/long_public.log) · [Gene effects](../../logs/long_evidence100.log) · [Contrasts](../../logs/long_signatures100.log) · [Held control splits](../../logs/split_external100.log) · [Linear](../../logs/long_forecast100.log) and [nonlinear](../../logs/long_trees100.log) models · [Intron masks](../../logs/introns_setup.log) · [Sense reads](../../logs/introns_sense.log) · [Opposite strand](../../logs/introns_opposite.log). The first two prediction jobs emitted a joblib warning that multiprocessing was unavailable. They were specified as single-worker jobs and completed serially.

[Reference archive](../../logs/long_reference_data.log) · [Supplement tables](../../logs/long_reference_sheets.log) · [First file suffix error](../../logs/long_reference_check.log) · [Diagnostic conflict with supplied gene lengths](../../logs/long_reference_suffix.log). Read the most recent [checkpoint](checkpoint.md) for which subsequent stages have finished and what analysis remains.

The [second diagnostic](../../logs/long_reference_length.log) shows the duplicate Pcdha11 mapping. The [completed reference check](../../logs/long_reference_unique.log) excludes both competing genes and records [665 RefSeq discrepancies](results/mellen_length_conflicts.tsv.gz) between the reported length and the endpoint difference. The latter rows were excluded before the substantial-overlap comparison. The BioStudies S2 table and joint GEO data agree on the methylation values for all 31,161 nonempty rows. The Excel extension warning is from read-only access with openpyxl. This analysis never writes the source workbook.

## Cross-resolution comparison and the control splits

[Results](README.md) · [Original hypotheses](predictions.md) · [Contact formula](../nuclear/trans.md). The following stages complete the work described in [the early checkpoint](checkpoint.md). Start from the same activated environment and the outputs of the first block. The seven additional public datasets referred to in these steps are four principal and three secondary trans maps in total. These were measured in the [normal and perturbation comparison](../nuclear/reproduction.md).

~~~bash
"$PY" -u "$g/contact_measure.py" public_extended
"$PY" -u "$g/contact_measure.py" lab25
"$PY" -u "$g/evidence.py" lab25
"$PY" -u "$g/signatures.py" lab25
"$PY" -u "$g/balance_split.py" lab25
"$PY" -u "$g/crossover.py"
"$PY" -u "$g/baseline.py" lab100
"$PY" -u "$g/adjacent.py"
~~~

[Other maps](../../logs/long_other_maps.log) · [Recount](../../logs/long_25.log) · [Measurements](../../logs/long_evidence25.log) · [Comparisons](../../logs/long_signatures25.log) · [Control matching](../../logs/split_external25.log) · [Crossover](../../logs/long_crossover.log). The 24 partitions in [balance_split.py](balance_split.py) use seed 1073. Each assay contributes control baseline choices and separate library effects. Both chemical forms share the same partitions, as do PC1 and the Hi-C measures. Shared numbers are a way to balance the assignment, not a presumption of animal identity. The predictions use the [original code](forecast.py) with the alternative feature sets, repeated on each held-out chromosome. The [first baseline check](../../logs/long_baseline100.log) halted at low match count. The [completed comparison](../../logs/long_baseline100_overlap.log) flags the low support and retains all the original cuts, with broader matches as described in the report.

[Neighbor comparison](adjacent.py) uses the saved ten interval classes per gene. The first [test](../../logs/long_neighbors.log) rejected a mistaken assumption that the balance on all eligible genes at 25 kb equaled the balance at 100 kb. There are 11 extra eligible genes at 25 kb. The [corrected analysis](../../logs/long_neighbors_common.log) holds all body weights to the common 98 genes, using the 100 kb control rotations throughout. It verifies the earlier full-body results for every selected contrast and partition on both maps before using the flank subset. For each gene, add the count numerators and matched expectations in both flanks separately, then divide the combined observed by the combined expected. Use the same ≥50% coverage requirement across both resolutions. On the common subset, renormalize the original weights within each arm. Exact mean balance need no longer hold after the coverage restriction. Files named neighbor_summary have ranges over rotations in columns lo and hi. Files named neighbor_effects give sample and chromosome intervals under the fixed weights. [Coverage](results/neighbor_coverage.tsv.gz) · [All rotations](results/neighbor_rotations.tsv.gz).

## Introns and splice junctions

A gene here is an autosomal GENCODE M10 gene span. Each of ten intronic segments is the appropriate genomic tenth in transcription order minus the union of all exons enlarged by 100 bp, all overlapping gene annotations on either strand, and both study blacklists. [Original construction](introns.py). Contributions can come from several disjoint pieces within a segment.

The first pysam calculation disagreed with featureCounts under its full-overlap rule ([historical failure](../../logs/intron_check.log), [source revision](checkpoint.md) 6f12fca). The [four-gene diagnostic](read_overlap.py) in one library found a major difference for soft-clipped fragments. Among the unoverlapped, clipped pairs without another insertion or deletion, featureCounts rejected all 43,750 as too little overlap. [All categories](results/intron_full_overlap_filter.tsv) · [Execution](../../logs/intron_overlap_audit.log). Across the full analysis the stringent featureCounts tally was 6,164,065, only 9.08% of the 67,922,639 retained with the aligned-base criterion.

I replaced the primary count with [an HTSlib tally](intron_pairs.cpp) of unspliced primary mate pairs. Both reads must be uniquely aligned on the same chromosome with at least one MAPQ ≥30. All reference-aligned blocks of both mates must fall in one gene and oriented tenth. Soft clips are not aligned bases. The numerator counts fragments once with the RNA orientation from the reverse-stranded library. I retained the opposite strand, unclipped and overlapping-mate alternatives. The new [pysam rerun](../../logs/intron_recount_read_pairs.log) explicitly checks the expected subset relation, instead of requiring these two **different** filters to agree. The second, required test is exact agreement of [all 2,480 pysam tallies with the primary HTSlib counts](results/intron_pairs_check.tsv.gz), including both orientations in four samples. [Build](../../logs/intron_pairs_build.log) · [Readout](../../logs/intron_pairs_all.log) · [Position models](../../logs/intronic_gradient.log).

~~~bash
"$PY" -u "$g/intron_check.py"
"$PY" -u "$g/read_overlap.py"
g++ -std=c++17 -Wall -Wextra -Wpedantic -O3 -I"$MARINER/include" "$g/intron_pairs.cpp" \
    -L"$MARINER/lib" -Wl,-rpath,"$MARINER/lib" -lhts -o "$WORK/retained/long_genes/intron_pairs"
"$PY" -u "$g/collect_introns.py" --threads 2
"$PY" -u "$g/gradient.py"
"$PY" -u "$g/junctions.py"
"$PY" -u "$g/components.py"
"$PY" -u "$g/relative.py"
"$MARINER/bin/Rscript" --vanilla "$g/check_components.R"
"$PY" -u "$g/figure.py"
~~~

* [Junction extraction](junctions.py) sums reported unique support in the STAR junction files across distinct annotated introns with an unambiguous parent on that strand. Decrement STAR column 2 by one, keep column 3, and match exact adjacent-exon gaps in the vM10 GTF. The strand code comes from the STAR call, subject to splice motif assignment. I require equality with the GTF strand. This is distinct from checking the mate-level transcript orientation in a BAM. I used [STAR's definitions](https://github.com/alexdobin/STAR/blob/master/extras/doc-latex/STARmanual.tex#L2329-L2358) and checked the original GTF hash. A junction absent from the high-confidence output contributes no reported support. That can differ from zero aligned fragments. A read supporting two junctions has two observations. The stricter rule requires the junction in **every** annotated transcript of that gene. [All junctions](results/junction_support.tsv.gz) · [14 individual files with checksums](results/junction_sources.tsv) · [Counts per gene](results/junction_counts.tsv.gz) · [Execution](../../logs/long_splice.log). Unique query names from BAMs reproduced 224 reported counts at random positive junctions (eight on each strand per library) and both previously verified Dnmt3a junctions for all 14 libraries. [Random checks](results/junction_checks.tsv) · [Earlier Dnmt3a positions](../rna/tables/dnmt3a_isoform_junctions_per_sample.tsv).
* [Correlations](components.py) use the same 14 preparations and age-balanced genotype difference of mean log₂ signals. Primary intron comparisons reproduce the earlier unspliced transformation, adding 0.5 before scaling by the TE library size factors. Junctions and TE gene signal here use 0.5 after scaling. Salmon uses normalized transcriptome counts plus 0.5. I recomputed the differences and required agreement with the earlier gene-level data where applicable. Normalize the **relative RNA** measures in [relative.py](relative.py) instead with a common addition before library scaling so that both depth factors cancel. Panels B and D differ slightly in this respect. The adjustment called normal in component results and abundance in relative results includes the same covariates. It includes log₂ length, CpG density, log₂ eligible intron span, log₂(1 + annotated junction count), log₂ mean signals with 0.5 added, independent normal granule expression at three ages, granule specificity, and independent acetylation at three ages. The external model in D leaves out the four nuclear RNA means. B1 and B2 are independent DNA assignments, with external features plus both fractions, their squares and product measured in control DNA of the other adult batch. Regress each measure on the fixed covariates over genes, then compare residuals. Ranks are computed after residualization. Chromosome intervals repeat these fits after omission. Individual library inference is conditional on estimated covariates and the given DNA weights.
* To estimate the repeatable portion of variation, form the matrix of gene-level changes, one column per unique numbered RNA comparison, or sex and batch pair for DNA. Center each column across genes, optionally after adjustment. Average all pairwise column covariances **except the diagonal**. Divide the covariance of the mean RNA and mean DNA changes by the square root of the product of those two separate signal estimates. Under a shared effect and independent mean-zero errors across pairs, each off-diagonal entry estimates shared variation. Estimates can be nonphysical when the conditions fail. The [omission table](results/component_omissions.tsv) also varies the numbering within both repeated-age strata. Equal-depth sampling uses sequential multivariate hypergeometric draws per gene with seed 532421. The primary analysis compares the same fixed set outside all long-transcript lists. [Coverage and sensitivity populations](results/component_support.tsv).
* The [first run](../../logs/long_components.log) compared two string labels in an inequality intended for numeric fields. The [second run](../../logs/long_components_columns.log) caught a divisor mismatch in an independent expression for the off-diagonal covariance. I restricted the subset check to all count fields and used the same G−1 divisor for both expressions across G genes. [Completed study](../../logs/long_components_variance.log) · [Relative slopes](../../logs/long_relative.log) · [Separate R check](../../logs/long_R_comparison.log). R rebuilt RNA sums from the intron pieces and individual junctions, regenerated DNA share, and reproduced the raw and adjusted correlations, slope and interval from these input data. [Numerical comparison](results/component_check.tsv). The figure's first two renders used the same code. The [final render](../../logs/long_figure_checked.log) corrected legend visibility and was inspected.
