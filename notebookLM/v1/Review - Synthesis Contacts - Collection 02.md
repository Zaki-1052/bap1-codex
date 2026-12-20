# Review - Synthesis Contacts - Overview

<!-- reviews/synthesis_contacts/README.md -->
# The strongest H3K27me3 regions lose distant partners early

**In mutant cerebellum, the strongest H3K27me3 regions show less preference for one another over long distances, even when their overall contacts with each other’s chromosomes predict an increase.** That resolves part of the apparent conflict between gains of short Polycomb loops and losses across chromosomes. Most of the short loops that strengthen connect a different set of sites. Across all nearby pairs, much of the increase follows a rise in each site's local contacts generally.

[Figure PDF](figures/preference.pdf) · [Library values](results/by_library.tsv) · [Results in fold units](results/preference.tsv) · [Methods and verification](methods.md) · [Current Hi-C paper versions and remaining corrections](versions.md) · [Decision record](design.md)

![Contact preferences in all 12 Hi-C libraries, short loop sites and distant-pair sensitivity](figures/preference.png)

## What changed at the same sites?

I ranked 86,094 autosomal 25 kb windows by adult control H3K27me3, before considering which pairs contact one another. The strongest 430 windows form the top 0.5%. For each Hi-C library, I divided observed contacts among these sites by the count expected if they used partners in proportion to each site's contact total at that range. The calculation preserves the separation profile within each chromosome and, for trans contacts, each site's total to each other chromosome. A ratio of 2 means twice the reference count. All possible pairs, including zeros, enter.

| Separation | P13 control → mutant | Adult control → mutant | Adult change, nominal 95% interval |
|---|---:|---:|---:|
| 100 kb to <1 Mb | 1.46 → 1.39 | 1.19 → 1.14 | −4.1% [−6.4, −1.8] |
| 1 to <3 Mb | 2.68 → 2.36 | 2.06 → 1.69 | −18.2% [−24.8, −10.9] |
| ≥3 Mb | 5.23 → 4.15 | 2.40 → 1.83 | −23.7% [−30.5, −16.4] |
| Other chromosomes | 4.35 → 3.36 | 2.57 → 1.92 | −25.1% [−33.1, −16.1] |

All three mutants are below all three controls at both ages for both distant measures. The maximum resolution of the two-sided genotype allocation check is 2/20. These [model-based intervals](results/contrasts.tsv) use variation across libraries. The genotype effects at P13 are already −20.6% [−33.0, −6.0] and −22.7% [−39.0, −2.1]. The direct age interactions are imprecise. Batch, sex distribution inferred from coverage and trans fraction differ with age. I would claim an **early deficit in distant preference**. I would leave its developmental progression open.

The same 224 bins with partner opportunities at all three primary ranges show adult changes of −4.1%, −22.5% and −26.3%. The short-to-trans preference ratio increases 30.2% [14.0, 48.6]. Removing all four Hox clusters with 1 Mb margins from the larger set leaves −1.1%, −20.3% and −21.5%. Restricting to the 269 strongest H3K27me3 bins that also rank in the top 2% for control RING1B gives −10.4%, −32.3% and −29.6%. Only the three 260810 RING1B controls were used. [Support](results/support.tsv) · [Omission and scale checks](methods.md#what-survives).

**H3K27me3 strength matters.** In the 8,179 windows ranked between 2.5% and 12% from the top, adult preference falls by only 2.1% in long cis and 3.6% in trans. The ratios of strong to comparison preference fall 22.1% [14.6, 28.9] and 22.3% [13.0, 30.6]. Strong H3K27ac sites, despite higher control preference, also show smaller proportional losses. These are distinct chromatin populations with different distributions of partners. Strong-site selectivity survives a [test for simple dilution toward independence](methods.md#what-survives).

## Why short loops can strengthen

The lab observed more short cis contacts in H3K27me3-rich regions and fewer long contacts ([3G](data/lab/F3G.csv), [3F](data/lab/F3F.csv)), with preferential trans loss at the strongest sites ([6C](data/lab/F6C.csv)). Both are visible on the new common grid. The [new analysis](results/main.tsv) separates two contributions.

* In the 8,179 comparison bins, nearby contacts rise **5.7%** relative to a distance-only reference within chromosomes. Accounting also for how many nearby contacts each bin makes leaves **−0.4%**. The shift toward nearby contacts is real in these libraries, with little indication that neighboring H3K27me3 sites generally prefer one another more.
* The strongest 430 bins show **22.0% less trans enrichment** relative to their chromosome-pair backgrounds. Their marginal totals would instead predict **4.1% more**. Together these imply **25.1% less preference** for one another. Contact availability alone misses the direction.

The subset of loop candidates differs. Of 247 stronger pairs labeled Polycomb at both ends in the [current adult 2F table](data/lab/F2F.csv), 231 pass the new mask and just **seven** connect two top-0.5% bins by midpoint. Seven of nine eligible loop candidates joining two such bins strengthen, so the small overlap does not imply they are protected. [Crosswalk](results/loop_membership.tsv).

I fixed the positions of 437 short P13 Polycomb loop candidates without using adult Hi-C. Their adult contact enrichment rises **15.5%** [9.0, 22.3]. Expected counts from the endpoints’ total nearby contacts rise 10.0%. The remaining increase is **5.0%** [−0.3, 10.6], or 3.6% [−1.6, 9.1] with raw counts. The adult-selected 305 pairs give +7.2% [3.2, 11.3] after adjustment. A modest increase at specific loop sites remains plausible. None of these comparisons shows that contacts released from one distant partner move to a particular nearby locus. [Loop estimates](results/short_loops.tsv) · [Matched-library differences](results/loop_differences.tsv) · [Selection rules](methods.md#which-loops).

## Does this imply Polycomb depletion?

**There is a relative H2AK119ub difference at these sites, but Hi-C cannot calibrate it.** In the strong versus comparison windows, the within-library H2AK119ub ratio falls in both P12 collections and all four adult collections. The changes are −0.210 log₂ [−0.323, −0.097] and −0.238 [−0.316, −0.160]. A single multiplicative normalization per library cancels. Region-specific recovery and signal-to-background changes can still matter. [By date](results/ub_by_date.tsv) · [All marks](results/marks.tsv).

In contrast, mean adult PC1 moves toward A by **+0.119** and **+0.123** in these two groups. The difference is −0.004 [−0.022, +0.014]. The very different losses of distant preference coexist with similar *average* compartment shifts. That does not control for individual shifts or other partners. Earlier [work at 1 Mb](../../investigations/architecture/README.md) also found substantial preservation of a normal developmental PC1 contrast. Neither PC1 result implies a preserved set of physical interactions.

Adult H3K27me3 itself gives a weaker result. Grouping sites by P12 H3K27me3 to keep adult measurements out of selection gives +0.006 [−0.244, +0.255] in the adult strong-to-comparison log₂ ratio, even as the same P12-defined top group shows adult long and trans preference deficits of about 23%. P12 H3K27me3 measured in adult-defined groups gives −0.479 [−0.730, −0.228]. [Selecting at the same age on separate dates](results/held_mark.tsv) also yields a smaller, less consistent adult difference. This leaves room for altered H3K27me3 and for folding changes that persist without proportional loss of that mark.

I agree with [Fable](../FABLE_REVIEW.md#what-happens-in-polycomb-domains) that a change in Polycomb-associated contacts is evident. The data favor weaker long-distance association at unusually strong sites. They do not identify fewer RING1B molecules, a limiting PRC1 pool, generalized heterochromatin opening or the transcriptional cost. The change could involve altered competence for long-range contacts, differences in local looping, or altered representation of nuclear states. [Primary studies and counterexamples](literature.md) explain why those alternatives matter.

The most direct discriminator for this part of the model would be to measure selected distal and short distances together in identified granule nuclei, with corresponding quantitative canonical PRC1 and H2AK119ub measurements. A lower frequency of close distal pairs within a mature cell state would weaken a mixture account. Preserved occupancy with altered distances would challenge simple site depletion. These would be new observations.


---

# Review - Synthesis Contacts - Literature

<!-- reviews/synthesis_contacts/literature.md -->
# What weak contacts can tell us about Polycomb

These were targeted primary-source checks following the earlier [architecture reading](../../investigations/architecture/literature.md) and [contact references](../../investigations/contacts/reading.md). They concern distinct systems. I used public searches about canonical PRC1, catalytic lesions, cohesin and neuronal contacts. This is not an exhaustive review.

* [Pletenev et al., Nucleic Acids Research 2024, DOI 10.1093/nar/gkae271](https://pubmed.ncbi.nlm.nih.gov/38647066/). The abstract and Fig. 4–5 captions compare sorted neuronal and non-neuronal nuclei from human Wernicke’s area. Long cis and interchromosomal associations at H3K27me3-rich developmental genes can be pronounced in neurons and can differ by neuronal subclass. The contact network and the overall compartment contrast need not covary. The cell-class comparison makes a bulk mixture explanation plausible. There is no Bap1 perturbation here.
* [Boyle et al., Genes & Development 2020, DOI 10.1101/gad.336487.120](https://doi.org/10.1101/gad.336487.120). [Primary manuscript](https://www.pure.ed.ac.uk/ws/portalfiles/portal/144079992/AAM_Rob_Illingworth_A_central_role_for_Canonical_PRC1.pdf), Figs. 3–4 and the analysis of activation versus distal interactions. In mouse embryonic stem cells RING1B removal and catalytic impairment have different effects on local domains and distal contacts. Disrupting contacts need not reactivate nearby genes. This matters when interpreting silent Hox loci with altered contact preference.
* [Blackledge et al., Molecular Cell 2020, DOI 10.1016/j.molcel.2019.12.001](https://doi.org/10.1016/j.molcel.2019.12.001). [Primary paper](https://ora.ox.ac.uk/objects/uuid%3Af0daa1fa-94da-4da9-8496-5cf543a9134b/files/m0b499fe1716272d9400045fbe95c529e), Figs. 1 and 4E–G. Biochemical tests show residual activity of the I53A mutant. In a more complete conditional loss of PRC1 catalysis, calibrated occupancy and Capture-C at 24 Polycomb target genes support a mechanistic connection between catalysis, canonical PRC1 and distant contacts. This qualifies any broad inference from the weaker allele in Boyle. Neither perturbation reproduces loss of BAP1.
* [Bsteh et al., Nature Communications 2023, DOI 10.1038/s41467-023-43869-w](https://doi.org/10.1038/s41467-023-43869-w). The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10710464/), especially Fig. 5 and the accompanying discussion of the Dlx2–Hoxd interaction, links altered cohesin regulation to disrupted long-range Polycomb loops in mouse embryonic stem cells. Loss of a specific contact need not require wholesale loss of repressive domains. This provides a concrete competing explanation. The cerebellar measurements do not identify a PDS5A defect.

The relevant distinction is between changes in contact preference, occupancy and enzyme activity. No study above calibrates these measurements against one another in the Ferguson Lab samples. The primary articles were accessible through a mixture of publisher, PubMed figure, manuscript and searchable article excerpts. Direct access to several full-text web pages and four of five Europe PMC full-text retrievals failed. The bibliographic records and cited sections, rather than redistributed articles, are retained here.


---

# Review - Synthesis Contacts - Versions

<!-- reviews/synthesis_contacts/versions.md -->
# Which Hi-C issues still apply?

**The lab has replaced several analyses discussed by Astra and Opus.** The checks below apply to the lab files I inspected December 20 around 02:05 UTC. The shared tree can change. [Paths, times and digests](checks/lab_sources.tsv) · [Supplementary source records](checks/loop_sources.tsv) · [Frozen lab extracts](data/lab/) · [Checker](code/versions.py) · [Snapshot log](logs/versions_corrected.log) · [Offline replay](logs/lab_replay.log). These are checks of files and calculations. They do not establish which artwork the lab has laid out or submitted.

## Fig 7 and S9

The [Opus finding](../opus_audit/hic_outside_note/verify/README.md) about discarded 100 kb biases applies to the earlier run. The [new generator](data/lab/F7_refit.source.py.txt) rescales inverse ICE weights, removes bins with invalid or out-of-range bias *before* the call and thins the deeper map to match autosomal trans depth before that mask. Fitted interchromosomal counts total 206.49 and 206.30 million in adults and 392.61 and 392.91 million at P13. Every log shows zero discarded biases among those supplied. I checked every reported anchor p-value against the fitted trans probability multiplied by the two new biases. Positive values agree to within 5 × 10⁻⁷ relative discrepancy. One P13 value per genotype underflows to zero both ways. This checks the applied bias and reported calls, without auditing global FDR or the callers' null model. [Fitted numbers](checks/F7_bias.tsv) · [New anchor table](data/lab/F7_manifest.csv).

The [new RING1B-positive 7H export](data/lab/F7H.csv.gz) contains 488 of 550 adult pairs. I verified the log₂ ratios from the two observed/expected columns. The complete export gives 344/488 weaker, median −0.582. Among 267 control-only calls, 266 are weaker. Among 89 mutant-only calls, zero are weaker. Among 132 called in both, 78 are weaker. [Split](checks/F7H.tsv). The union still depends on detection in these same maps. Matching depth corrects a concern, but the control-only and mutant-only directions are still nearly built in. These counts are a description of this selected list. They cannot estimate the proportion of all pairs that truly weaken. Do not use Opus’s old candidate counts as replacements for this new version. The [new independent-site analysis](README.md) asks whether the aggregate direction holds without any trans detection cutoff.

## Figs 2, 3 and 6

I checked all 39,344 coordinates of [the current finest-resolution table](data/lab/F2_finest.tsv.gz) against independent selection by resolution and starts from the Phase 1 candidate graph. The [2A table](data/lab/F2A.csv.gz) uses 38,055 of these and counts 4,133 gains and 2,925 losses. It shares all 38,055 coordinates with the 38,066 in Astra’s earlier finest analysis. They are not identical populations. The [current 2F](data/lab/F2F.csv) has 247/497 gains where both ends are distal H3K27me3 without H3K27ac, versus 3,886/37,558 other pairs. The old lowest-FDR resolution choice has been replaced. The initial loop candidates still come from the Hi-C experiment.

Fig 3C uses a different definition from 2F. The [3C source](data/lab/F3_pairing.source.py.txt) groups anchor midpoints into 20 kb bins and checks for a strengthened and weakened loop at the same anchor bin. Its [staged table](data/lab/F3C.csv) contains **either** anchor H3K27me3 and neither H3K27ac. The stronger loop is shorter at 56/61 such bins, with median spans 315 kb for the stronger versus 1,575 kb for the weaker set. A common 20 kb bin need not be the same factor-binding site. Both the shared-anchor and the both-Polycomb loop sets use selected contacts. [3F](data/lab/F3F.csv), [3G](data/lab/F3G.csv) and [6C](data/lab/F6C.csv) already report the lab’s distance and intensity dependence. The new contribution here is the comparison after controlling for each endpoint's contacts at the relevant range.

Fig 2E now uses [the exact placement sampler](data/lab/F2_spatial.source.R.txt) for the mark block. The generator samples allowable starts within the footprint by rejection. It tests containment on the first iteration per worker. I verified that all 24 displayed spatial observed counts match [the new source table](data/lab/F2E_spatial.csv) and that [the staged log₂ O/E](data/lab/F2E.csv) is the ratio to its respective permutation mean. The signs of the base-pair odds and interval O/E still differ in five cells. They describe different statistics. The [generator](data/lab/F2_stage.source.py.txt) retains the historical capped inputs. The spatial null asks what uniform positions of those widths within the footprint would yield. It does not preserve local correlation or require each position to be an observed tested peak. I did not re-run the permutations or certify the lab’s significance levels.

## Fig 1C and S1F

[The revised staging](data/lab/F1_stage.source.py.txt) uses a common source for each mark's query and tested universe. It masks PC1 bins before merging, and [the run](data/lab/F1_test.source.R.txt) checks containment. This addresses the historical universe and masking issues. However, **the new inputs labeled full peaks are the summit annotation fields.** Every one of the seven staged sets matches `seqnames,start,end` from the Output sheet with the BED conversion. None matches the corresponding full interval in `Peak_Chr,Peak_Start,Peak_End`. For adult H2AK119ub, 40,850 of 40,852 rows are 401 bp. The median full peak is 2,337 bp. [Field identity](checks/lab_widths.tsv) · [Earlier workbook audit](../../memory/fullpeaks.md).

I reconstructed all 48 adult and 24 early mark and ATAC comparisons with the updated targets and the lab’s whole-interval mask, on both geometries. The new staged numbers match. **All 72 odds ratios retain their direction with the correct full widths.** The largest absolute change is 0.0532 log₂ or less including rounding. For adult H2AK119ub gain versus other tested peaks overlapping control A, the new field gives 12,544/16,412 versus 19,969/24,230, log₂ OR −0.531. Full peaks give 12,579/16,411 versus 20,010/24,221, log₂ OR −0.534. [Both versions, all cells](checks/geometry.tsv) · [Earlier full-peak figures and intervals](../../paper/fullpeaks/effects.tsv).

Either describe the summit annotation windows used here or replace them with the full-peak fields, subtracting one from `Peak_Start` only, and regenerate the associated displays and tests. Do not relabel the existing odds ratios as full-width results. The current versions already reverse the earlier positive 1C interpretation for H2AK119ub gain. This check uses the original masks for the paper results, while our new contact tests use the extended chromosome 8 exclusion.
