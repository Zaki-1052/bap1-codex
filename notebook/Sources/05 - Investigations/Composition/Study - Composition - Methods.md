<!-- investigations/composition/methods.md -->
# Adult cerebellar reference analysis

[Interpretation and figures](README.md) · [Test history](../../memory/hypotheses.md) · [Reference literature](../../literature/README.md)

## Public data and alignment to lab measurements

I used [GSE213262](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213262) and the supplementary cell table supplied in the laboratory's copy of [Liu et al.](https://doi.org/10.1038/s41586-023-06805-y). The supplementary CSV is `repos/mariner_hi-c/biomodal/non_cg_analysis/comparison/41586_2023_6805_MOESM5_ESM.csv`. [Source search](code/atlas_metadata.py) · [Series inventory](results/atlas_series.tsv) · [GEO alignment](code/align_atlas.py) · [Cerebellar subset](results/CB_cells.tsv.gz). These are adult male C57BL/6J nuclei dissected at P56–63. The authors pooled material across animals and targeted an 11-to-1 ratio of NeuN-positive to negative cells during sorting. Reference nuclei are not any of the lab's mice. Their sampling frequencies do not estimate the composition of this lab's preparation.

Selection preceded the site-level comparison. The 391 reference nuclei include 96 Granule, 40 Purkinje, 40 Golgi, 40 MLI (molecular layer interneurons), 40 Bergmann glia, 40 oligodendrocytes, 24 PLI (Purkinje layer interneurons), 24 MLI Cdh22, 20 vascular leptomeningeal cells, 10 oligodendrocyte progenitors, 10 astrocytes and 7 endothelial cells. The [sample sheet](results/reference_manifest.tsv) retains published subclass, cell group, dissection, library, accession and URL. The 12-class choice emphasizes the cerebellar cortical populations. It lacks specific unipolar brush cells, deep nuclear neurons, microglia and developing granule cells. The annotation included only one cerebellar microglial reference. The [RNA results](../rna/COMPOSITION.md) make the unipolar brush-cell issue particularly interesting.

Within each of the five dissections, [get_cells.py](code/get_cells.py) alternates sorted source sample labels between two halves. Within each class, it samples cells across preparations and halves with seed 614103. These are disjoint preparation splits. Overlap among contributing animals is unresolved. Changing the training half does not create two independent experimental replicates.

The [parser](code/parse_allc.cpp) reads one-based cytosine positions from compressed ALLC tables. It stores zero-based coordinates, autosome number, strand-specific context, modified and total counts. It retains CG and CAC only. The latter remains available in work/ but is not used to infer CG composition. [Source hashes and recovered totals](results/reference_provenance.tsv) cover 11,287,247,585 original rows, including 457,413,819 autosomal CG rows. The first file for each type was retained in scratch for a [second Arrow-based parser](code/audit_parser.py). The two implementations agreed row by row on 41,045,621 filtered records. The [additional coordinate audit](results/parser_audit.tsv) verifies a sample on every autosome and strand. See [log](../../logs/atlas_parser.log).

For each reference, [aggregate.py](code/aggregate.py) moves the reverse-strand cytosine to the plus-strand start of the same CG dyad and sums all counts across both strands. It requires **all** resulting autosomal coordinates to agree with the mm10 reference. Of 457,413,819 autosomal CG observations, 442,881,134 have common sites across all 16 lab libraries. They contribute 488,361,758 read calls. The [count table](results/reference_counts.tsv) includes extra rows for Granule split by anatomical source or major label prefix. Use only the 12 original category names for the totals. These alternate splits are sensitivity checks, without an assumed functional identity for each label.

[panel.py](code/panel.py) builds a sparse matrix carrying a weight of 1/(eligible loci × observed dyads in that locus) per CpG occurrence. Two disjoint flanks are pooled within each element. Reused positions in overlapping windows can carry extra weight. The [population summary](results/target_sets.tsv) distinguishes distinct and repeated positions. A second calculation of the genotype effect using these matrices agrees with the earlier independent spatial, 25 kb and Frank estimates [within 0.000001 points](results/lab_check.tsv). The P12 data define common coverage with the adults. The adult mean uses eight adult libraries. The primary outcome is 100 times classified 5mCG + 5hmCG, expressed in percentage points. The separate full-modification mode uses the vendor's classified plus unclassified modified calls divided by modified plus unmodified.

## Sparse coverage and uncertainty

Within a class, reference dyads receive a modified fraction from their pooled counts across nuclei. The primary analysis uses the weighted average at covered sites. It adds the difference between the grand laboratory mean on all sites and that mean on the covered subset, with the same weight convention. This correction assumes unobserved sites are similar *in their departure from the lab template* to the observed sites. It can fail. We preserve both versions in the [reference results](results/reference_targets_sum.tsv). Support is the fraction of original dyad weight measured by that reference.

[common_sites.py](code/common_sites.py) also restricts to sites covered in the lab and all members of a set of reference classes. The six classes are Granule, Purkinje, Golgi, MLI, Bergmann and oligodendrocyte. Nine adds PLI, MLI Cdh22 and vascular leptomeningeal. A participating class need only have one read somewhere within the class at a given CG. Each eligible locus must have at least one such dyad in *both* core and flank. Recompute all lab and reference means at the same sites. This is stringent and selects a smaller population, particularly in the 12-class analysis.

Each control–mutant pair is a common stratum defined by sex and adult sequencing batch. The reported adult 95% intervals use a t critical value with 3 degrees of freedom and the standard error of the four stratum differences. These intervals differ slightly from the main spatial analysis, which uses additive sex and batch terms and 4 residual degrees of freedom. In a balanced design the estimates agree. The permutation diagnostic uses all 16 sign assignments. The small number of pairs limits exact resolution. Sign exchangeability and the t model are assumptions. The intervals describe only variation between lab libraries in these sets.

## The mixture question

For fixed positions, let A be the matrix of reference percentages with rows corresponding to genomic sets and columns to cell types. Let p and q be proportions of DNA by type in control and mutant. With constant per-type profiles and no position-dependent recovery differences, the expected change is

```
D = A (q − p) + b
p and q each nonnegative with sum one
```

Here b allows a uniform offset between the lab genotypes. The primary linear programs use a one-point cap on its magnitude. We also fit zero, five and effectively unrestricted (100) bounds as sensitivities. An arbitrary genotype-independent difference in baseline across platforms cancels in D. The cell-specific *differences* in A must still transfer.

For one scalar contrast with no offset, the largest change per unit mass transferred is the range of that contrast over cell classes. For several contrasts, the vector of all changes lies within the convex hull of vectors of pairwise class differences. A bound on total variation distance shrinks this hull linearly about zero. The shaded feasible sets in the [figure](figures/adult_sum.pdf) use two contrasts that subtract the higher-ATAC set from the lower one within a given position. These subtractions cancel b. The diagram conditions on the estimated reference matrix.

[mixtures.py](code/mixtures.py) uses scipy.optimize.linprog with HiGHS. It finds minimal total variation by minimizing the sum of nonnegative variables each exceeding or equaling a component of q − p. At optimum this equals ½ times the sum of absolute differences. Feasibility requires each predicted component to fall inside the associated lab interval. An alternative objective finds the smallest common extra margin that allows a joint fit. These are compatibility diagnostics, not simultaneous statistical tests. Reference means also have sampling error. Programs check recovered constraints and use a two-class example with known solution. The [joint table](results/mixture_joint_sum.tsv), [optimizer outputs](results/mixture_solutions_sum.tsv) and [marker tolerance sweep](results/mixture_extremes_sum.tsv) include infeasible cases.

[stress.py](code/stress.py) adds the measured early stage profiles as possible sources and separately tests an unknown component. The unknown fraction in each mixture equals one minus the sum of reference weights. For each location independently, the missing DNA can contribute 0 to 100 times that fraction. It can have different profiles in each condition. This is a deliberately permissive bound. [missing.py](code/missing.py) imposes additional scenarios requiring approximate agreement with absolute lab levels across all panels, allowing up to five points of chemistry offset and one more point in mutants. It independently reproduces the simple bound when those absolute constraints are removed. Floors on the granule component are illustrative. The optimal weights in these stress tests are not estimates of composition.

## Marker sensitivity and an external comparison

[markers.py](code/markers.py) considers nonoverlapping 2.5 kb tiles with ≥10 laboratory-supported CpGs, excluding the two lab masks. 735,004 tiles qualify. 502,186 are also away from all tested ATAC and H2AK119ub centers and the external DHS centers (±2,000 bp). In one reference half, shrink each class's measured rate toward the same-tile pooled rate with eight pseudo-observations. Rank its difference from the other 11 classes' equally weighted mean. Require ≥8 reads in the target and ≥50 in all others. Use 500 extreme tiles per arm, keeping only one per 100 kb bin within a marker list. Lists for different arms, types and fold assignments can overlap. [Marker positions](results/markers.tsv.gz) · [Denominators](results/marker_sets.tsv).

Measure those groups in the other reference half and in the lab, then reverse. For a given marker universe, fit the 48 group means together (2 folds × 12 types × 2 arms), separately per adult lab library, minimizing squared error with a simplex constraint and a ±5-point library offset. The group means are correlated. We do not use the number of marker sets as a sample size. Variants include individual arms, individual source splits and raw or subdivided reference profiles. [Library weights](results/mixture_weights_sum.tsv) · [Input marker profiles](results/reference_markers_sum.tsv) · [Lab values](results/lab_markers_sum.tsv). The rank of the selected training marker and performance in the other source half are different quantities.

[transfer.py](code/transfer.py) tests a different selection among the same 2.5 kb tiles. For the six best-sampled classes, require ≥8 reads each in one half. Shrink toward the pooled six-class tile rate with five pseudo-observations. The primary comparison keeps tiles with granule CG modification ≥15 points below the mean of the five others. The active set requires a Sarropoulos CRE midpoint inside the tile with at least four counts per million in each of the male and female P63 granule-cell samples. Comparison tiles must have no CRE midpoint with ≥1 count per million in either within the tile or the adjacent 1 kb. Thus “quiet” means lower detection in a finite reference. Sensitivities vary the discrimination threshold, restrict to ≥10 counts per million, or use Frank DHS calls. The P63 signal uses published peak-matrix entries scaled by their sum within each library and cell population. It is not a count of all molecular fragments.

A logistic model estimates probability of active-group membership from the six shrunk profiles and their squares, GC fraction and log dyad count and their squares, discrimination squared and four interactions. The overlap weight is 1 minus fitted probability for an active tile, fitted probability for its comparator. In-sample standardized differences must be below 0.005. The other half of the public samples provides a diagnostic on observed rates for all 12 classes. Coverage, baseline chemistry and class profiles need not be identical. The chromosome sensitivity draws 19 autosomes with replacement 5,000 times with seed 557103, holding weights fixed. The laboratory intervals use paired library differences. [Weights and effects](README.md) reflect exploratory choices.

## Re-run

The [core site panel](../../code/core/README.md), [Frank anchors](../development/methods.md), [ATAC and other paired panels](../spatial/methods.md), [25 kb table](../contacts/README.md) and [Sarropoulos processing](../lineage/) are upstream dependencies. Under the workspace root use the dedicated Python environment and write outside shared data.

```bash
source research/code/activate.sh
c="$RESEARCH/investigations/composition/code"
mkdir -p "$WORK/retained/atlas" "$WORK/scratch/atlas"
"$PY" "$c/atlas_metadata.py"
"$PY" "$c/align_atlas.py"
g++ -O3 -Wall -Wextra -std=c++14 "$c/parse_allc.cpp" -o "$WORK/retained/atlas/parse_allc" -lz
"$PY" "$c/get_cells.py" --workers 3
"$PY" "$c/audit_parser.py"
"$PY" "$c/aggregate.py" --mode grid
"$PY" "$c/aggregate.py" --mode collect --workers 3
"$PY" "$c/aggregate.py" --mode check
"$PY" "$c/panel.py" --stage panels
"$PY" "$c/panel.py" --stage lab --mode sum
"$PY" "$c/markers.py" --stage learn
"$PY" "$c/markers.py" --stage project --mode sum
"$PY" "$c/panel.py" --stage reference --mode sum
"$PY" "$c/mixtures.py" --mode sum
"$PY" "$c/common_sites.py" --create --mode sum
"$PY" "$c/stress.py" --mode sum
"$PY" "$c/missing.py" --mode sum
"$PY" "$c/transfer.py" --prepare --mode sum
"$PY" "$c/display.py" --mode sum
```

The live run collected cells and pseudobulks in disjoint blocks, with the same selection and final verification. The full equivalent commands above can replace the staged retrieval. Individual logs record the exact commands. [Source files](../../logs/atlas_link.log) · [Parser build](../../logs/build_atlas_parser.log) · [Interrupted and resumed stages](../../logs/atlas_transfer_note.md) · [All cells](../../logs/atlas_cell_complete.log) · [Aggregates](../../logs/atlas_verified.log) · [Reference](../../logs/atlas_target.log) · [Marker training](../../logs/atlas_markers.log) · [Marker projection](../../logs/atlas_project_again.log) · [Model](../../logs/atlas_mixture.log) · [Shared sites](../../logs/atlas_strict.log) · [Stress](../../logs/atlas_stress.log) · [Omitted profiles](../../logs/atlas_unrepresented.log) · [Regulatory comparison](../../logs/marker_context.log) · [Final plot](../../logs/mixture_plot_final.log). The [first plot](../../logs/mixture_plot.log) stopped because variants splitting Granule into subtypes lack a single corresponding column. I summed their separate weights, then rerendered and inspected the plot after a layout adjustment.
