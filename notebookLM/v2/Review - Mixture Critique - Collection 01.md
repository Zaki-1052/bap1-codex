# Review - Mixture Critique - Overview

<!-- reviews/mixture_critique/README.md -->
# Could a different mixture explain the CG contrast?

**No change in DNA weights among the seven well-covered mature classes reproduces the contrast at their shared sites. A broader mixture explanation has to account for much larger changes inside these same panels.** In an exploratory comparison chosen in one adult DNA batch and measured in the other, explaining the strongest tenth requires shifting at least **26% of the DNA** between fixed profiles even if the relevant cell states are entirely absent from the atlas and there is a uniform genotype offset. This is a constraint on a model of the data. It does not identify a change within granule cells.

[Scope and timing](plan.md) · [Derivations](technical.md) · [New public DNA reference](sources.md) · [Reproduction and logs](reproduce.md)

## Rechecking the original claim

I used the two disjoint groups from [the original analysis](../../investigations/direction/mixture.md). Both normally gain at least 20 points of total modified CG. In A, adult mutant H3K4me3 and RING1B are higher. In B, adult mutant H3K27ac is lower. The DNA changes below are mutant minus control percentages. The positive contrast is the change in B minus that in A.

I recovered the reported effects and reference profiles from retained library and individual nucleus data. Across 248 comparisons the [largest absolute discrepancy](logs/core.log) was below 0.000001 point. On 2,926–3,055 A and 6,682–6,808 B windows with at least one identical CpG in seven mature reference classes, the contrast is **17.25 points**. Even replacing every measured DNA source by another gives at most **7.03**. [Each adult sex-by-batch comparison](results/fold_bounds.tsv) exceeds its own limit by at least 9.47 points. The seven-class discrepancy persists on omitting any source preparation or dissection and on subdividing granule nuclei by region or cluster.

The twelve-class result is less secure. Using identical dyads leaves as few as 357 A and 702 B windows. Allowing the underlying mixtures to differ in every split raises its average limit from 8.13 to 8.30 points against 17.04. Finer granule subdivisions or dropping an entire dissection can remove the discrepancy on smaller subsets. Among the 391 individual nuclei, none had an A minus B value as negative as that in mutant DNA measured on exactly that nucleus's sites. Each has at least 244 windows on both sides. Nuclei were purposefully sampled and have different sites. [Coverage and omissions](results/coverage_limits.tsv) · [Cell scores](results/nucleus_summary.tsv)

## What the developing granule profiles add

**The normal granule references differ strongly in absolute modification but very little in the contrast.** The [public DNA search](sources.md) identified [Laas et al.](https://doi.org/10.64898/2026.05.05.722847) BS-only sequencing of enriched P7 precursors and sorted P21 granule nuclei. I used Methbase's processing of the original reads. I used the [deposited tracks](sources.md#why-the-deposited-marks-cannot-recover-the-total) separately to check coverage and subtraction. Each age has one preparation record. Age, purification, chemistry and laboratory can all contribute to differences from mature reference nuclei.

![DNA percentages in A minus B for laboratory and reference sources](results/profiles.png)

[Vector figure](results/profiles.pdf) · [Plotted values](results/plotted.tsv) · [Code](figure.py). The shaded range is the seven mature classes. MLI denotes molecular layer interneurons. A filled dot for P12 or adult laboratory DNA averages the four overlapping selections. The upper tenth on the right was ranked in the opposite adult DNA batch. Each column requires identical positions across sources within an assignment, including ≥5 calls per dyad at both public ages. The tissue-specific levels need not transfer across experiments.

| Source on this support | A | B | A minus B |
|---|---:|---:|---:|
| P7 precursors | 23.40 | 34.64 | −11.25 |
| P12 control cerebellar DNA | 26.64 | 38.18 | −11.54 |
| P21 granule nuclei | 30.76 | 41.25 | −10.49 |
| Mature granule reference | 53.20 | 64.38 | −11.18 |
| Adult lab controls | 60.44 | 69.75 | −9.31 |
| Adult lab mutants | 50.10 | 76.65 | −26.56 |

Exchanging all of the mature granule profile for the measured precursor profile would lower A and B by 29.81 and 29.74 points, respectively. It would change A minus B by just −0.07 [−0.93,+0.80] points. Substituting P21 would change it by +0.69 [+0.09,+1.29]. The actual mutant minus control change in A minus B is −17.25. All intervals in this review resample chromosomes, holding measured DNA and assignments fixed.

For example, matching the decrease of 10.35 points in A would require shifting 34.7% of all DNA from the mature granule profile to P7, assuming no other changes. This predicts **−10.32 points in B, where we observe +6.91**. Using P21 in the same calculation predicts −10.66. This is a [prediction calibrated on A](results/substitution.tsv), with no independent estimate of cell abundance. Even the adult lab control contrast falls 1.18 points above the nearest of these ten normal profiles. An absolute fit of reference levels requires calibration. The range comparison relies on the differences between reference profiles carrying over.

Including the two earlier granule preparations and P12 control DNA with the seven mature classes gives a maximum shift of **7.80** points, a shortfall of **9.45** [7.53,11.28]. The shortfall is 9.51 requiring one public call and 9.96 requiring ten. Including He et al.’s two normal WGBS age groups and the independent adult nanopore reference on still narrower common support gives 7.77 [5.79,9.65]. The strongest tenth has a shortfall of 21.17 [17.50,25.11] on the seven-class plus early support. Its twelve-class version has as few as 41 and 58 windows and is inconclusive [−5.16,+24.86]. [Every level](results/laas_levels.tsv) · [All comparisons and sensitivity](results/laas_summary.tsv)

An arbitrary recovery change for one cell class relative to another between panels could weaken this constraint. Including the three earlier profiles lowers the minimum relative recovery ratio from 4.88 in the initial adult-only calculation to 2.34 in the new comparison. This is one reason to distinguish a failure of uniform DNA substitution from a general exclusion of all cell-state explanations.

## A larger constraint that needs no reference atlas

In the adult DNA batch used to select the normal rise, I ranked windows by the observed genotype difference. I took the largest decreases in A and largest increases in B, retaining the strongest tenth within each group. I then measured both sets in the other adult batch. The rank uses adult mutant DNA, so this tests how reproducible the large differences are across batches. The same analysis was repeated for both P12 screens and both adult batches. Four distinct pairs of measured DNA pools carry the adult evidence.

| Fraction retained | A windows | B windows | ΔA | ΔB | Minimum DNA shift with uniform offset | Minimum control DNA replaced without an offset |
|---|---:|---:|---:|---:|---:|---:|
| All | 3,032–3,173 | 6,988–7,126 | −10.34 | +6.77 | 8.55% | 22.66% |
| Strongest 10% | 304–318 | 699–713 | −27.62 | +24.46 | 26.04% | 50.60% |

These estimates use all eligible positions shared by the 16 lab libraries. In the first assignment the test-batch changes reach at least five points in the predicted direction at **310/314** A and **696/704** B windows. They reach at least 20 points at 241/314 and 454/704. One A and zero B estimates reach five points in the opposite direction. The remaining three assignments show similar rates. [All assignments and thresholds](results/rank_check.tsv) · [Bootstrap bounds](results/bounds.tsv) · [Individual pool estimates](results/split_results.tsv)

* The strongest tenth gives a 52.08-point contrast [50.75,53.40]. The largest possible change in a two-panel difference is 200 points per unit of shifted DNA. This gives a 26.04% [25.38,26.70] lower bound on average total variation in DNA weights. Without a genotype offset, the larger single-arm change gives 27.62% [26.09,29.08]. Intervals here resample chromosomes conditional on the selected groups and measured pools. They do not include uncertainty across mice, reference preparations or analytical choices.
* Under the stronger assumption of replacing a common fraction of representative adult control DNA with an arbitrary source, the minimum 50.60% replacement [49.38,51.78] would require that source to be 4.19% modified in A and 100% in B. A component with that profile could constitute at most 20.17% of the P12 control DNA. Even replacing all adult DNA gives an upper bound of 26.50% for the corresponding component at P12. Selective loss of a particular control subpopulation is a different model. [How these bounds work](technical.md#a-state-that-was-also-present-at-p12) · [All fractions](results/occupancy.tsv)
* The same ranking gives pilot WGBS changes of −30.31 and +24.98 points for the first male pair, −26.19 and +28.72 for the second. Their contrasts are 55.29 [45.55,64.28] and 54.91 [36.67,71.82]. Each pair uses windows ranked using the other batch. The first covers 152 A and 348–359 B windows. The second covers only 46–47 A and 100–104 B. These donors also contributed to the measured evoC pools. The pilot checks a second chemistry with shared biological material.

## How little could break the original argument?

Three different assumptions matter.

1. **Unrepresented cell profiles.** In the seven-class calculation the original panel averages alone can be matched with just 5.30% missing DNA per condition, if all other DNA changes class and the missing profiles are opposite extremes. Adding the strongest tenth and the other nine tenths as separate groups increases this minimum to 12.59–12.81% across assignments. Allowing missing material only in mutants raises it to 29.40–30.09%. These fits allow an unrestricted uniform genotype offset and match differences, without requiring absolute percentages to transfer. [Optimization and adverse examples](technical.md#unknown-components-added-to-the-measured-classes)
2. **Unobserved dyads.** Extrapolating to every laboratory site is risky. For the full seven-class comparison, allowing any missed reference CpG to take any value can increase the possible shift to about 25 points. Matching the lab contrast then requires at least one class and panel's missed sites to differ from its measured sites by 29–34 points in the weighted mean. With twelve classes, sparsity makes about four points sufficient for this contrast alone. Filling in absent values cannot repair the discrepancy at the jointly measured sites. [Missing-site calculations](results/missing_dyads.tsv)
3. **Differential recovery.** The adult mutant/control depth ratio in A divided by that in B averages 0.954, falling to 0.893 in the strongest tenth. Restricting to windows with normalized depth ratios within 10% of one leaves 16.36 and 51.70 points, respectively. Cell-specific recovery that varies by panel and preferential recovery of modified versus unmodified calls have different consequences. The former would need at least a 4.88-fold change in relative recovery between some measured classes across the two panels, or 2.58-fold with P12 bulk added. More flexible molecule-level bias remains possible. [Assumptions and thresholds](technical.md#two-kinds-of-differential-recovery)

I would retain the conclusion about the specific reference mixtures, and qualify any inference about cell counts, a general maturation delay or a cell-autonomous response. Neither these profiles nor normal accessibility data measure state abundance in these particular DNA libraries.


---

# Review - Mixture Critique - Sources

<!-- reviews/mixture_critique/sources.md -->
# Normal DNA profiles for developing cerebellar granule cells

## Two preparations with a relevant lineage

The [Laas et al. preprint](https://doi.org/10.64898/2026.05.05.722847) ([PMID 42146441](https://pubmed.ncbi.nlm.nih.gov/42146441/)) is associated with [GSE329815](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329815). The [bisulfite subseries GSE329502](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329502) contributes an independent example of immature granule DNA in the same species. I checked the title, organism, material, chemistry, age labels, sorting and computational processing against the four public **sample records**. I also checked the [preprint methods](https://www.researchgate.net/publication/404649555_Long-term_maintenance_of_H3K27me3_in_postmitotic_neurons_is_dispensable_for_gene_expression_regulation) on pp. 26–27 and 31–32. The parallel treatments, depth filters, alignment and subtraction agree with the sample metadata. One record per treatment and age provides no estimate of variance between animals. Two sequencing runs per record do not establish additional biological samples.

| Preparation | Bisulfite only, total CG modification | Oxidation plus bisulfite, 5mCG |
|---|---|---|
| P7, enriched precursors | [GSM9705183](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9705183), SRX33154112 | [GSM9705184](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9705184), SRX33154113 |
| P21, sorted granule nuclei | [GSM9705185](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9705185), SRX33154114 | [GSM9705186](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9705186), SRX33154115 |

The labels require care. The deposited P7 protocol describes C57BL/6J pups at P5–7, with Percoll enrichment of proliferating precursors and preplating to remove other cells. P21 nuclei were selected using NeuN and NeuroD1. These are two stages and two preparations. The early profile cannot represent every immature or postmitotic state, nor can a P7–P21 comparison be read as maturation in a fixed cell population. They provide specific tests of replacing more mature DNA by the measured profiles. The lab genotypes are absent from this reference.

The two BS-only records have “5hmC” in their titles. The treatment metadata and processing description make a crucial distinction. The original **BS-only reads** measure total bisulfite-resistant CG. The authors describe subtracting the corresponding oxBS signal for the **deposited 5hmC tracks**, after mm10 alignment with Bismark, with count and upper-depth filtering. The supplied 5hmC bigWigs have minimum zero. Their coverage differs from the 5mC tracks. Adding the two tracks need not invert the processing. I kept all four unaltered and checked their overlap at the selected dyads. The primary estimate uses a separate processing of the BS-only reads.

[Direct file URLs, sample metadata and checksums](results/laas_tracks.tsv) · [All eight raw run IDs, links and MD5 values](results/laas_runs.tsv) · [Retrieval](download.py) · [Checks](geoqc.py)

## Independent processing of the same BS reads

[The Smith lab's Methbase](https://github.com/smithlabcode/methbase) publishes [mm39 tracks for SRP696030](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=mm39&g=hub_8415_SRP696030). The archived hub description had a stale private-series label. NCBI records give public status from 11 May 2026 and ENA gives 15 May 2026 for these runs. The experiments and treatments agree across GEO, ENA and UCSC. The hub methods for this study describe cutadapt, abismal alignment, retaining uniquely aligned reads, merging paired reads, random choice among potential PCR duplicates and counting both strands in DNMTools. [The DNMTools sym method](https://dnmtools.readthedocs.io/en/latest/sym/) describes the strand merge. The hub does not specify every command or random seed. I used its actual released values, without equating them to the authors' own Bismark estimates. The two processing methods share sequencing material.

I used the [official UCSC REST interface](https://genome.ucsc.edu/goldenPath/help/api.html) to obtain the BS-only methylation and coverage signals. Requests cover all autosomes in regular intervals determined by chromosome size. The source returns fractions at six significant digits and integer depth. I verified the paired rows, 0-based coordinates, strict ordering, limits on response sizes and complete coverage against the independent mm39 CpG grid. A depth-zero row conveys no measured proportion. The possible error in the fraction times depth must be below 0.5 read and the observed product must fit an integer within rounding tolerance. I used that integer divided by depth. No numerator is inferred at zero coverage.

For each laboratory dyad I reused the [conserved mapping](../../investigations/nanopore/coordinates.py) requiring a reciprocal single-block alignment of the full 8-mer centered on the CpG, on the corresponding chromosome, with identical sequence after orientation. This is stricter than a reciprocal two-base lift. The [independent check](../../investigations/nanopore/check_map.R) covers all inversions plus sampled sites and boundaries. The genomic lookup uses the mm39 forward cytosine even for inverted mappings. The stored strand indicates lift direction. The input BS measurements are already strand-merged, so no orientation-specific phenotype can be tested.

[Raw track inventory](results/methbase_tracks.tsv) · [Retrieval implementation](methbase.py) · [Reciprocal grid](map_tracks.py) · [Site comparison](laas.py)

## Literature and search scope

I searched generic terms for whole-genome bisulfite sequencing, DNA methylation in cerebellar granule neurons and precursors, granule progenitors in medulloblastoma, and postnatal mouse cerebellum. A focused [public ENA metadata search](public.py) for mouse runs used five text fields and the terms cerebell, granule and medulloblas, with a separate query for methylation-related WGS and OTHER records. The [bisulfite](results/ena_bisulfite.tsv) and [other](results/ena_other.tsv) study tables include false matches such as dentate granule cells. The search can miss abbreviated sample labels and protocols. It does not establish that these are the only usable references.

* [Hovestadt et al., Nature 2014](https://doi.org/10.1038/nature13268) describe whole-genome bisulfite sequencing of three pooled mouse P4 cerebellar granule neuron precursor preparations in the methods and Figure 1. Their [EGA study](https://ega-archive.org/studies/EGAS00001000561) lists PedBrain datasets, without an identifiable public P4 per-CpG profile in the metadata I inspected. The paper's [GSE54880](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54880) accession refers to methylation arrays. These normal mouse precursor measurements would be an additional biologically relevant test if available.
* [Zhou et al., PLOS ONE 2016](https://doi.org/10.1371/journal.pone.0162063) present a developmental difference in staining between proliferating and differentiating granule cells. Whole-cell staining cannot constrain this panel contrast at specified genomic positions.
* [The Liu et al. adult study](https://doi.org/10.1038/s41586-023-06805-y) and [existing processing notes](../../investigations/composition/methods.md) supply the 391 adult reference nuclei. [Mellén et al.](https://doi.org/10.1073/pnas.1708044114) supply adult granule evidence. Their [locally available transcript-level tables](../../investigations/architecture/literature.md#sorted-neuronal-dna-modification) do not address these 500 bp sites. Their underlying sequencing reads were not reprocessed here.
* [Sarropoulos et al.](https://doi.org/10.1126/science.abg4696) provide developmental ATAC profiles. The [lab state-mixture study](../../investigations/state_mixture/README.md) describes early-state shifts at some markers and failure of uniform substitution at others. Its most direct sign test uses losses of modified CG in one group. Our A and B both gain in control development. A fraction of ATAC fragments is not an independent constraint on DNA abundance in the evoC libraries.

### Coverage audit

The [retrieval ledger](results/methbase_downloads.tsv) and [mapped counts](results/mapped_counts.tsv) cover 20,395,559 mm39 autosomal CpG positions in each experiment. All reported positive-depth fractions were compatible with integer counts under the precision check. The laboratory position grid contains 18,698,728 dyads. Of these, 18,695,200 have a reciprocal conserved mapping and 77,362 are inverted. At least five calls were available at 18,462,842 mapped P7 and 18,484,435 mapped P21 positions. The analysis further restricts these to the selected regions and sites observed in every source in each comparison. High-depth outliers can reflect mapping or repeat structure. A sensitivity removes positions with more than 100 calls in either public sample.

## Why the deposited marks cannot recover the total

Primary Astra suggested that treating a one-based coordinate as a BED start might produce the severe asymmetry in the P7 5hmC track. I checked all 18,226,778 autosomal mm10 reference CpGs with the nearest CpG more than four bases away. The table counts sites with a finite value at each offset from the forward C, including explicit zero. The expected two positions are 0 and +1. A global one-base shift of a double-stranded profile would instead put them at +1 and +2.

| Deposited track | 0 | +1 | +2 |
|---|---:|---:|---:|
| P7 5hmC | 312,281 | 13,030,202 | 371 |
| P7 5mC | 13,253,968 | 13,238,489 | 1,496 |
| P21 5hmC | 11,687,924 | 11,672,432 | 191 |
| P21 5mC | 9,815,907 | 9,797,597 | 492 |

A global coordinate shift does not explain this. At isolated sites the P7 5hmC signal is supplied at the G position 41.7 times more often than at C. Every autosome shows the same direction. This is a property of the released track. Coverage, filtering, strand assignment or a processing choice could generate this asymmetry. A preference for biological hydroxymethylation on one strand is not established.

When P7 5hmC was present at +1, P7 5mC was present only at +1 in 2,065,258 cases, only at 0 in 1,617,342, at both in 8,681,957 and at neither in 665,645. Only 807 of these 13,030,202 sites had 5mC at +2. On adding marks at the same +1 position, 781,163/10,747,215 sums exceeded 100.0001%. Pairing +1 with 0 gave 1,856,270/10,299,299 above that threshold. Thus same-position pairing is more consistent than opposite-position pairing, but even same-position pairing does not invert a per-position subtraction of the reported 5mC percentages. Simply setting negative 5hmC estimates to zero would not itself generate those sums if the 5mC values matched exactly.

[All offsets](results/geo_offset.tsv) · [Both pairing conventions](results/geo_overlap.tsv) · [All sums](results/geo_pair.tsv) · [By chromosome](results/geo_offset_chrom.tsv) · [Script](strand_offsets.py)

On the original 1,019,291 direction CpGs, I required a positive or zero value for both marks on each strand and BS coverage ≥5 at both ages. Pairing the author values and averaging the two strands gave an average 8.75 points more than the Methbase BS total for P7 at 16,590 dyads. The corresponding excess for P21 was 7.28 points at 180,728. Requiring complete deposited data at **both** ages leaves just 3,659 dyads before applying A and B or the normal-gain screen. The differences compare two processing pipelines, assemblies, filters and strand weighting schemes. The estimates from the sums serve only as a check on the processing. [Coverage and differences](results/geo_checked.tsv) · [Limited common panel](results/geo_panels.tsv)

As an independent coordinate check I took all 493,178 isolated chr19 CpGs from the local mm10 FASTA, read the original bigWig interval starts and ends, and looked up their values by interval containment. The counts at all six offsets and counts of positive values agreed with the first calculation. All recorded chr19 intervals have width one. The same-site sums reached 110% at both offsets in both age groups. On P7 at the +1 offset, 5,051/313,455 paired sums exceeded 105%, and none exceeded 110%. The existence of a sharp ceiling here does not identify how these products were generated. The investigator is checking the source reads separately. [Recount](check_positions.py) · [Values by position](results/chr19_check.tsv) · [Log](logs/positions.log)
