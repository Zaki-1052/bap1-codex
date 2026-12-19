<!-- reviews/final/coordinates/README.md -->
# One base at the edge of a DNA interval

**The adult H2AK119ub association survives the coordinate correction. One gained peak no longer passes the 5mCG and total modified CG cutoffs.** In the early dataset, adding the missing base makes a further 22 summit windows measurable. A few individual effects change appreciably. I would use the restored intervals below for new analyses. Keep the historical coordinates for reproducing the laboratory and previous Astra counts.

[Corrected peak figure](peak_changes.pdf) · [Corrected gene figure](equivalence.pdf) · [All changed calls](changed_calls.tsv) · [Original calculations](../../../investigations/counts/README.md) · [Cohorts and software](../../../investigations/assay_model/methods.md).

## Where the discrepancy enters

The [lab inputs and archived jobs](../../../investigations/spatial/legacy/) define the historical results. Modality used the **zero-based position of the forward C and an exclusive right bound**. My P12 reconstruction verified the convention by recovering the exact measured counts, means and depths. In this audit I re-read every autosomal CpG and recovered all original regional integer counts before changing the intervals. The [adult gene release difference](../../../investigations/counts/versions.md) is already in those integers and is held fixed.

* **Adult H2AK119ub.** The PI BED entries equal the one-based, closed `Peak_Start` and `Peak_End` in the full-peak DiffBind table. The width equals end − start + 1. BED conversion requires subtracting one from the start. All 40,852 autosomal entries in the PI lists agree on direction with the source. [Seventeen additional full peaks](omitted_adult_peaks.tsv) without assigned summits were absent from the PI selection and remain outside this correction. All 40,497 measured intervals are retained.
* **P12 H2AK119ub.** The PI inputs give the one-based coordinates of a 401 bp summit, or 400 bp under the historical BED interpretation. Every distinct autosomal window matches the separate `_summits_400bp.bed` export after lowering the left coordinate by one. Of 39,337 initial rows, 21 lack summit coordinates. The 38,942 autosomal rows include [one duplicate](P12_duplicated_summit.tsv) on chr8. Two separate full peaks were assigned that same summit with identical below-threshold status. I counted its DNA once, as in the historical DMR comparison. Of 38,941 distinct intervals, 31,561 originally had a qualifying CG, increasing to 31,583.
* **Genes.** The supplied modality gene BED has the GTF start minus one, as expected, but also the GTF end minus one. I restored the last base. All 20,593 supplied distinct autosomal records matched full GENCODE vM25 spans after that change. I checked by gene ID, symbol, chromosome and boundaries against a separate GTF import in R. The 20,098 early and 20,109 adult measured records include distinct intervals that can share a symbol. The tested counts are unchanged.

[Inputs and hashes](inputs.tsv) · [Flow of regions](flow.tsv) · [Direct BED import](../../../logs/endpoint_bed_import.log) · [Endpoint checks](recount.py).

## Re-estimated outcomes

I refit paired-count edgeR with sex at P12 and sex plus batch in adults. Each observation is one library from a three-mouse pool. The first check recovered the prior count-model q values on the same coordinates. I then restored the endpoints, once holding the testing family fixed and once including new measured regions. Each eligible forward C requires mean depth ≥10 across eight libraries. Each region requires positive usable depth in every library. The models test 5mCG, 5hmCG and total modified CG separately. Total includes modified calls without an assigned type.

| Comparison | DNA increases at H2AK119ub gains | DNA increases below H2AK119ub cutoff | OR [95% genomic interval] |
|---|---:|---:|---:|
| Adult 5mCG | **4,967/16,471** | 2,243/19,085 | 3.24 [2.97,3.54] |
| Adult total | **5,466/16,471** | 2,219/19,085 | 3.78 [3.38,4.22] |
| P12 5mCG | 13/2,215 | 23/29,141 | 7.47 [3.07,18.19] |
| P12 total | 19/2,215 | 39/29,141 | 6.46 [2.77,15.04] |

These are descriptive odds at q < .05, with direction from the fitted genotype coefficient. Intervals omit whole autosomes and use a t multiplier on log odds. The original calculation used chromosome bootstrap intervals. Absolute P12 detection is low despite the large odds ratios. The early and adult rows differ in geometry, selection and support.

* At the 16,471 adult gains the corrected 5mCG test also finds 1,291 decreases and 10,213 without a resolved direction. Any positive estimate gives 10,781/16,471 vs 8,592/19,085. For total modification the counts are 12,134 vs 9,126, with 895 supported decreases at the gains. The one affected [chr2 peak](changed_calls.tsv) remains positive. Its +6.66-point 5mCG estimate becomes +5.72, with q .022 to .051. Its +7.97-point total becomes +6.01, with q .019 to .067.
* Only 14/40,497 adult peak intervals add a callable CpG. Among the previous P12 windows 379/31,561 add one. Of these 158 change the 5mCG estimate by more than one percentage point and 51 change its sign. No existing P12 peak crosses the count-model q cutoff. The [new regions](P12_peaks.tsv.gz) add one gain and 21 below-threshold H2AK119ub sites.
* Gene bodies add a measured position at 234 adult and 207 early records. Seven adult and two early gene tests cross the q cutoff. Olfr549 changes through refitting and multiple testing without a new position. [All 11 altered gene and peak tests](changed_calls.tsv) are available. P12 now has 1,179 5mCG calls, including 1,074 decreases. The 277 early genes with lower 5mCG and higher 5hmCG are identical.
* Adult genes with higher 5mCG and lower 5hmCG change from 5,560 to 5,559. Of these, 1,253 have higher total modification and 309 lower at q < .05. The [recomputed equivalence tests](equivalence.tsv) support a change inside ±1 point at 179 of 5,559, compared with 3,627 estimates inside the margin. Another 534 are supported above +1, nine below −1 and 4,837 unresolved. The [earlier groups](early_groups.tsv) retain their 100/244 versus 0/245 and 15/49 versus 0/50 reversal counts. The [GST intersection](gst_confirmed.tsv) gains one comparison gene. The [5mCG gap](gst_pools.tsv) remains +1.89 points.
* New studies using the [independent BED conversion](../../../code/core/regions.py), 500 bp tiled DNA and strand-specific positions do not rely on these old DMR boundaries. Other historical plots have not all been redrawn.

[Adult peak categories](adult_peaks_calls.tsv) · [Odds and masks](adult_peaks_enrichment.tsv) · [Adult genes](adult_genes_calls.tsv) · [Early peak categories](P12_peaks_calls.tsv) · [Early odds](P12_peaks_enrichment.tsv) · [Early genes](P12_genes_calls.tsv) · [Early effect shifts](P12_peaks_changes.tsv) · [Adult shifts](adult_peaks_changes.tsv) · [Plot data](plot_peaks.tsv) · [Gene histogram](plot_gene_counts.tsv).

## Does the difference with age persist at the same positions?

**Yes on the mean-effect scale.** The lab's adult §102 input uses full peaks but the P12 input has summits. I measured DNA at both ages in both geometries for each age's H2AK119ub selection. Require a unique 401 bp summit centered within the corresponding full peak. Exclude Cre and reference artifact intervals in either geometry. Require at least one usable call in all 16 pools and mean coverage ≥10 separately at each age at each included CpG. Both windows must have data. Average equally per CpG within a region and then equally across regions. The sites are identical across ages within each geometry. A summit window can extend outside the full peak.

For each library subtract mean total modified CG at peaks below the H2AK119ub cutoff from that at gains. Subtract controls from mutants within sex and adult batch or P12 suffix. The last column tests the difference of these effects between ages, with a Welch interval on four observed differences at each age. Suffixes are identifiers, without assumed animal pairing. [All 16 source profiles by region](age_comparison.parquet) · [Pool and genomic intervals](same_peak.tsv) · [Eligibility](same_peak_support.tsv).

| Selection and geometry | Gains / other measured | P12 contrast | Adult contrast | Adult − P12 [95% pool interval], points |
|---|---:|---:|---:|---:|
| P12 full spans | 2,186 / 28,628 | +0.90 | +2.30 | +1.40 [1.29,1.51] |
| P12 summit | 2,186 / 28,628 | +0.86 | +2.32 | +1.46 [1.24,1.68] |
| Adult full spans | 14,537 / 15,401 | +0.87 | +3.20 | +2.33 [2.13,2.53] |
| Adult summit | 14,537 / 15,401 | +0.86 | +3.33 | +2.47 [2.11,2.84] |

The 5mCG comparison shows a similar trend. The 5hmCG component varies. Over the full spans its contrast changes by −0.32 points using P12 selection but +0.47 using adult selection. These sets have some shared sites. The total response increases even among the **early** H2AK119ub gain loci. Different interval widths alone cannot explain that observation. Age, preparation and cohort remain inseparable. The association does not establish that ubiquitination caused subsequent deposition. Even at the adult-selected intervals the mean 5mCG effect at P12 is +0.18 in gains and −0.63 below cutoff. The difference does not imply a large absolute increase at P12.

## Download and rerun

The zero-based, half-open BED4 files carry chromosome, start, exclusive end and group or gene ID. The separate header-bearing tables follow the region schema of the lab's supplied modality input with `Chromosome`, `Start`, `End`, `Annotation`, `Name` and chromosome labels without `chr`. The peak names use the corrected coordinates. These are autosomal. I ran the count reconstruction and R import locally. I did not launch the vendor toolkit on the remote cluster.

| Analysis | Standard BED4 | Labeled regions | Counts and eligibility | Results by site |
|---|---|---|---|---|
| Adult peaks | [BED](adult_peaks.bed.gz) | [Regions](adult_peaks_regions.tsv.gz) | [Counts](adult_peaks.tsv.gz) | [Models](adult_peaks_effects.tsv.gz) |
| P12 peaks | [BED](P12_peaks.bed.gz) | [Regions](P12_peaks_regions.tsv.gz) | [Counts](P12_peaks.tsv.gz) | [Models](P12_peaks_effects.tsv.gz) |
| Adult genes | [BED](adult_genes.bed.gz) | [Regions](adult_genes_regions.tsv.gz) | [Counts](adult_genes.tsv.gz) | [Models](adult_genes_effects.tsv.gz) |
| P12 genes | [BED](P12_genes.bed.gz) | [Regions](P12_genes_regions.tsv.gz) | [Counts](P12_genes.tsv.gz) | [Models](P12_genes_effects.tsv.gz) |

The count-table columns `start,end` are historical keys. Use `zero_based_start,exclusive_end` for BED intersections. `source_idx` links measured rows to earlier interval counts. `row_id` also indexes unmeasured regions. `original_call` and `original_q` refer to my paired-count test at historical coordinates. `endpoint_call` and `endpoint_q` correct coordinates at fixed eligibility. `call` and `q` also admit newly measured rows. Signs −1, 0, 1 denote supported decrease, below threshold and supported increase. The column `effect` is in points. `beta` is the edgeR log₂ odds coefficient. “Invariant” is the original label for H2AK119ub below cutoff.

After the [count analysis](../../../investigations/counts/methods.md), [fixed autosomal grid](../../../investigations/acquisition/reproduce.md) and [GST handoff](../gst.md), repeat from the workspace in a separate copy.

~~~bash
set -e
source research/code/activate.sh
d="$RESEARCH/reviews/final/coordinates"
"$PY" -u "$d/recount.py"
"$MARINER/bin/Rscript" --vanilla "$d/check_ranges.R"
for stage in adult P12
do
    for unit in genes peaks
    do
        "$MARINER/bin/Rscript" --vanilla "$d/refit.R" "$stage" "$unit"
    done
done
"$MARINER/bin/Rscript" --vanilla "$d/impact.R"
"$PY" -u "$d/paired.py"
"$PY" -u "$d/finalize.py"
"$PY" -u "$RESEARCH/investigations/counts/figures.py" --corrected
~~~

[Input reconstruction](../../../logs/endpoint_bed4.log) · [P12 peaks](../../../logs/audit_coords_p12_peaks_part1.log) · [P12 genes](../../../logs/audit_coords_p12_genes_part1.log) · [Adult peaks](../../../logs/audit_coords_adult_peaks_part1.log) · [Adult genes](../../../logs/audit_coords_adult_genes_part1.log) · [Follow-up](../../../logs/endpoint_followup.log) · [Common coverage](../../../logs/endpoint_shape.log) · [Checks](../../../logs/endpoint_audit.log) · [Updated figures](../../../logs/endpoint_figures.log).

The [first pass](../../../logs/endpoint_recount.log) caught the duplicate P12 summit. The [second](../../../logs/endpoint_checked.log) stopped on a case-sensitive P12 manifest key. The [third](../../../logs/endpoint_verified.log) completed. After the fit I changed the gene export to standard BED4 and added separate region tables. The four source count tables remained byte-identical to the [recorded checksums](../initial/recovered_counts.sha256). The [direct import](check_ranges.R) reported a patch-version warning for rtracklayer. All gene and peak coordinates and labels matched. [Earlier copies](../initial/).
