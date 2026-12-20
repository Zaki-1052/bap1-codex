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
