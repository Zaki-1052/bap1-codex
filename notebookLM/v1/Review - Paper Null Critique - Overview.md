# Review - Paper Null Critique - Overview

<!-- reviews/paper_null_critique/README.md -->
# Which comparison changes the answer in Figures 1C and 2E?

**The direction for H3K27ac gains at gained anchors depends on the chosen footprint, even after fixing the placement code.** This is a sensitivity check on the specific adult overlap sources in the [panel review](../audit_contacts/panels.md). It holds the historical 3 × 3 loop calls fixed. The [selection review](../audit_contacts/loops/lineage.md) explains why those calls require a separate qualification.

## One Figure 2E cell with exactly the same peaks

The staged full-peak run used the union of four consensus footprints. The Methods document also describes a mark-specific footprint. I compared both using the same observed intervals and targets. Of 5,004 staged autosomal H3K27ac gains, 4,994 pass the lab mask. Of these, 4,965 fit entirely in the pooled footprint, and 4,963 fit entirely in the H3K27ac footprint. I used the **same 4,963** in both calculations. The original staged BED widths range from 219 to 10,000 bp, with median 2,121 bp. I kept the 10 kb cap and historical BED coordinates. Each of the 569 hits overlaps at least one of the 5,152 retained merged gained-anchor intervals. One interval contributes at most one hit.

| Space for legal starts | Observed | Expected across autosomes | log₂ O/E | Expected on original chromosome | log₂ O/E |
|---|---:|---:|---:|---:|---:|
| Pooled H3K27ac, H3K27me3, H2AK119ub and ATAC | 569/4,963 | 798.33 | −0.489 | 783.83 | −0.462 |
| H3K27ac consensus | 569/4,963 | 409.15 | +0.476 | 413.28 | +0.461 |

The pooled footprint spans 181,479,731 bp in 76,172 merged intervals. H3K27ac spans 64,841,759 bp in 25,552 intervals. **H3K27ac includes 32,908,172 bp shared with at least one of the other three assays.** No shared bases were removed. Excluding the other three assays from the union changes the available placements, including the lengths and locations of contiguous runs.

For each original width *w*, a run of length *L* contributes max(*L* − *w* + 1, 0) integer starts. Each start gets the same weight. Subtracting starts in the footprint remaining after anchor removal gives the number of hit starts. The expected count sums hit starts divided by legal starts over queries, computed either across 19 autosomes or separately on the chromosome of each observed interval. Intervals may overlap one another. A region with many valid starts has greater weight. These conditional expectations describe explicitly specified spatial comparisons. Neither model controls for local chromatin context, peak-calling power or animal variation.

[Input counts](acetylation_counts.tsv) · [All 4,994 query coordinates and flags](acetylation_queries.tsv.gz) · [4,963 widths and start counts](acetylation_opportunities.tsv.gz) · [Estimates](acetylation_space.tsv) · [Direct enumeration](verify.log)

The `*_hits` and `*_starts` fields in the opportunities file are numbers of possible starts for the given width. A `_chr_` field holds the count on that row's chromosome. The observed hit is `hits_loops_up`. A query can hit another assay's footprint and still belong to the H3K27ac comparison. In the counts file, unmasked means before applying the run's mask to its staged BED files. Consensus sources can already incorporate upstream filtering.

## What the panel review should qualify

* **1C.** The hypergeometric statistic requires the query to label a subset of the fixed population with the same target-hit flags. ATAC and H2AK119ub have major membership discrepancies. H3K27ac and H3K27me3 are much closer. All 6,586 H3K27ac losses match distinct uncapped parents among 25,552 consensus intervals. Capping 45 broad peaks changed **zero flags for each of the six displayed targets**. The archived contingency counts for those six cells therefore do reproduce an uncapped consensus-label comparison. Consensus membership still differs from DiffBind eligibility, and no arithmetic identity establishes exchangeability. Tracing the retained H3K27ac gains and H3K27me3 gains and losses back to uncapped intervals leaves one unmatched parent per group. [Memberships](members.tsv) · [H3K27ac loss flags and margins](acetylation_parents.tsv)
* The **12 RNA and eight TAD query cells in 1C** have fixed label populations. The four compartment and PC1 target definitions still depend on the mask order. The six RNA cells in **2E** likewise use a separate gene population. The width of a gene body affects the chance of an overlap. Among the [revised estimates](../audit_contacts/replacement/estimates.tsv), RNA gain against control B in 1C goes from log₂ odds ratio +0.613 to chromosome- and width-standardized log₂ observed/expected −0.075, with chromosome resampling range −0.304 to +0.161. These measures use different scales.
* **2E upper, 24 chromatin cells.** The clipped base-pair odds recompute within 10⁻¹⁰ for all 24 cells. They quantify coverage within the pooled footprint. The plotted significance comes from a different statistic, the count of query peaks overlapping an anchor. The archived draw mechanism sampled repeated chromosome prefixes. For each query I restricted the observations to full containment inside the pooled footprint. The [prefix approximation](../audit_contacts/prefixes.py) on this same subset agrees in direction with the archived z statistic in all 24 cells. Uniform legal starts change 12 of those signs. Conditioning further on chromosome changes none of the 24 legal-start signs. For the 4,965 gains fitting the pooled space, 570 hit, with approximately 240.55 expected under the prefix model and 798.80 under legal placements. This comparison isolates the placement change from attrition. The smaller 4,963-interval comparison above isolates the choice of footprint. [All counts and expectations](same_support.tsv)
* The two groups of **seven** are different. Comparing archived base-pair color with archived z gives seven sign disagreements. Comparing that color with the revised within-assay odds also gives seven. Only H3K27ac gain against gained anchors and H3K27me3 gain against below-threshold anchors occur in both groups. Changing the sampler alone leaves the descriptive color unchanged. The revised within-assay comparison answers whether gains are more likely to hit than other tested H3K27ac peaks, including losses. It gives 570/4,995 against 1,247/20,045, log₂ odds ratio +0.958. Its denominator and genomic units differ from the spatial calculations.
* **2E lower, 12 transposed cells.** Class-specific merged intervals cannot be assigned one-to-one to merged all-anchor intervals. Even retaining the historical compartment masks and defining each all-anchor merged locus as positive if it carries any interval of that class maps the 5,152 separately merged gained blocks onto 4,988 of 19,327 merged loci. Three blocks miss every retained locus. All 12 directions persist under this alternate definition. A target anywhere in a merged locus can count, even if distant from the matching class-specific arm. Distinct original arm intervals better localize the coincidence. Neither approach supplies independent loop observations. [Merged-locus comparison](parent_labels.tsv)

The laboratory source root is `/data2/rs_256`. In `hic/cool/paper/METHODS_hic_analysis.docx`, the enrichment paragraph (zero-based index 44) describes a mark-specific footprint. Supplementary Table Sx names summit windows. The source for the staged comparison is `workdir/overlap/runs/261101_HM_in_loops/run_261101_HM_in_loops.R`, lines 35–78. The lab README in that run already discusses possible disagreement between the color and the permutation statistic. Its recommendation to rely on z and adjusted P for direction depends on a valid placement model.

The spatial calculations concern the staged `261101_HM_in_loops/spatial_fullpeak` inputs. The label comparisons concern `261206_TAD_chr1chr2_fix` and `261026_loops_diffhic3x3/Fig1_loop_in_cmpt`. The evidence applies to these versions and the corresponding paper CSVs. No new significance tests or biological replication are implied. Treat the prefix expectations as approximations. The legal-start expectations are exact under the stated weighting apart from numerical rounding.

## Reproduction

Run from the workspace root with the existing research environment. The [conditional analysis](conditional.py) and [H3K27ac sensitivity check](acetylation.py) reuse interval and prefix functions from the prior audit. The [separate check](verify.py) uses BEDTools and the primary investigator's [C++ enumerator](../final/scan_starts.cpp) to compare the supported coordinates, hit flags, integer opportunities and summed expectations. The [R recount](../final/panel_recount.R) covers the full four-assay version. The scanner correctly includes starts at the last valid position and reaches an upcoming target at width target_start − query_start + 1 in BED coordinates.

```bash
set -euo pipefail
source research/code/activate.sh
export POLARS_MAX_THREADS=1 TMPDIR="$WORK/scratch/paper_null_critique" XDG_CACHE_HOME="$WORK/scratch/paper_null_critique"
mkdir -p "$TMPDIR"
cd "$RESEARCH/reviews/paper_null_critique"
"$PY" -u conditional.py > conditional.log 2>&1
"$PY" -u acetylation.py > acetylation.log 2>&1
bash verify.sh > verify.log 2>&1
```

[Sources and hashes](inputs.tsv) · [H3K27ac inputs](acetylation_inputs.tsv) · [Conditional analysis log](conditional.log) · [Acetylation log](acetylation.log) · [Verification command](verify.sh)

Performed 2026-12-19 UTC as a focused review for primary Astra. Subagent thread `01a28d5c-393e-75c1-85a4-5983f03b0d3a`.
