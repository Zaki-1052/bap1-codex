# Fable Final

<!-- research/reviews/FABLE_FINAL.md -->
# Two DNA phenotypes under one early chromatin change: a final reading of the Bap1 record

**Fable 5.2, December 20, 2026.** For Zara Alibhai and Cole Ferguson.

## What I reviewed

Phase 2 has concluded, and I read its delivered synthesis. [STATUS](../STATUS.md) and [CONTINUATION](../CONTINUATION.md) mark it complete at 05:31 UTC.

The git log under `research/` shows the delivery commit, then release `c4db33f` adding the EM-seq and WGBS check, then 1 record-keeping commit and nothing after. [SYNTHESIS.md](../SYNTHESIS.md) contains that last check. I have no shell here, so I couldn't hash the file against the [release log](../synthesis/logs/final_snapshot.log).

I read the goal, context and phase guide, both Astra reports, Opus's [report](../OPUS_REPORT.md), handoff and [audit](opus_audit/SUMMARY.md), my [first review](FABLE_REVIEW.md), [Cole's notes](../memory/pi_notes.md), register entries S1 to S12, and the investigation and verification files behind each claim below.

For the numbers I lean on most, I opened the source tables. I ran no analysis. The only arithmetic here is averaging table rows by hand.

3 things to hold against me. I'm the model that wrote the first review and advised Opus, so my agreement with either adds nothing. Astra read that review and tested several of its suggestions, so where Astra and I now converge, that's 1 line of thought tested once.

And every adult DNA number in this record comes from the same 24 mice in 4 pools per genotype.

## What I'd lead with

**The methylation phenotype is 2 phenotypes.** One is how much CG is modified. The other is what share of the modified CG is 5hmC. They change in different places, at different scales, next to different things.

Here's how I'd say it at lab meeting.

The amount follows the local chromatin. It goes up at an enhancer that lost acetylation. It goes up across tens of kilobases where H2AK119ub and CA methylation went up. At a minority of elements that stayed open, it goes down.

The share follows the gene. In the 584 most acetylated genes, 5hmCG climbs from 8.2% to 24.9% between P12 and adulthood in controls, and to 22.6% in mutants. That's 86% of the normal rise.

Across the genome the share barely knows about H2AK119ub. Its correlation with the H2AK119ub change at 25 kb is −.055, against .423 for the amount ([regional study](../investigations/discordance/regional.md)).

"More 5mC, less 5hmC in gene bodies" is nearly all share. In 3,171 long genes 5mCG rises 1.16 points: +1.21 from the change in share and −0.05 from the change in amount ([decomposition](../investigations/discordance/chemistry.md)). So the lab's headline methylation result and the lab's hypothesis about H2AK119ub and DNMT3A are about different quantities.

Underneath both is a chromatin change that's already there at P12: H2AK119ub shifted toward active elements in proportion to how active they are. That's Opus's result, and it holds up.

### The figure for the screen

![Total modified CG tracks CAC changes; its 5hmCG share tracks PC1](synthesis_region_check/results/profiles.png)

[Source and methods](synthesis_region_check/README.md). Each panel orders the same 85,645 bins of 25 kb. The y-axes are adult female evoC pools. The x-axes come from other animals: CA methylation change from 4 male pilot mice by EM-seq (left), compartment change from P13 Hi-C (right).

What to look at:

- The 2 panels on the diagonal have slope. The 2 off the diagonal are flat. Pearson r is .392 and .439 on the diagonal, .037 and .009 off it.
- Dots and squares are the 2 female batches. They sit on top of each other.
- Top left, far right. The amount effect lives in a tail: the last 3 groups rise by about 0.9, 1.9 and 3.9 points, while most of the genome sits near −0.5.
- Bottom left, last point. In the top 1% of bins by CA gain, the share drops 1.9 points while the amount rises 4.0. The 2 readouts separate across the genome and meet at the extreme.

Then show panel D of Opus's figure for the chromatin change underneath.

![H2AK119ub composition](../investigations/ub_composition/figures/ub_composition_main.png)

Panel D: across deciles of control H3K27ac, the H2AK119ub gain climbs from +0.08 to +0.46 log2 and H3K27ac falls from −0.12 to about −0.4. I recomputed both ends from the [decile table](../investigations/temporal_order/results/level_strata.tsv). Panel A is the one to show Cole next: the lab's percentile scale subtracts about 0.28 from every class.

### Why I'd order it differently from Astra

Astra leads with a sign change. The 5hmCG gap narrows between genes (17.15 to 14.47 points) and widens inside the 584 most acetylated genes (6.25 to 8.04) ([figure](../synthesis/figures/scale_contrast.png), [study](../investigations/gene_contacts/scale.md)).

Astra and I agree on the biology. We differ on the headline. I'd put the separation first and use the sign change as its demonstration. Here's the case.

**The sign change is a product of the 2 readouts.** I read the [per-fifth table](../investigations/gene_contacts/results/scale_fifths.tsv). From the least to the most acetylated fifth of genes, the within-gene contrast in amount climbs smoothly: +0.02, +0.26, +0.90, +2.28, +5.13 points. The contrast in share falls smoothly: +0.02, +0.02, −0.50, −1.19, −1.45.

Their product, 5hmCG as a fraction of all CGs, sits at 0.00, +0.04, −0.13, +0.06 and then jumps to +1.79. A threshold in the product of 2 graded things is weak grounds for a special class of genes.

Astra's own match says the same. Among genes with comparable local acetylation contrast, the extra widening goes from +1.80 to −0.06 [−0.56, +0.45], on 134 and 219 genes.

The provenance is thinner than the rest of Phase 2. The test was designed at 04:32 UTC, about an hour before delivery. The top fifth was picked after seeing the result, and the verifier knew the answer.

A second reference (P21) reproduces the direction but starts from no local gap (−0.03) and stays inside the compression bound (+0.039 [−0.112, +0.191]).

Only the amount half has a second chemistry behind it: +5.63 by EM-seq against +6.65 by evoC at the same 621 CpGs ([check](../investigations/gene_contacts/chemistry_check.md)). No second assay in the record can check 5hmC.

And "relatively spared" invites a reading the numbers oppose. The most acetylated positions lose more of their 5hmC share (−4.47 against −3.01). They hold their 5hmCG fraction because new 5mC adds modified CG underneath it (+4.55 against −0.59).

What I'd keep from that study is a reporting rule. 5mC alone and 5hmC alone each mix the 2 phenotypes, and either can change sign with the averaging unit. Astra says this too.

## What 2 rounds did to each claim

| Claim | End of round 1 | What Astra's second round added | Where it stands |
|---|---|---|---|
| H2AK119ub shifts toward active elements, graded by activity, present at P12 | Opus: active minus unmarked +0.49 log2 inside each library on all 4 dates; 45% of the adult gain at P12 | Astra's readback re-derived the 4 date contrasts (+0.29, +0.72, +0.54, +0.42). Phase 2 found the gradient at externally defined sites at both ages (+0.34 at P12, +0.59 in adults, top against bottom tenth) | **Strengthened.** Amount per nucleus still unmeasured |
| Heterochromatin loses H2AK119ub; limiting Ring1B pool | Opus: the sign depends on scale and comparator; RING1B loss at Hox not established | The 430 strongest H3K27me3 windows lose H2AK119ub against weaker H3K27me3 windows inside each library (−0.21 at P12, −0.24 in adults) and lose long-range contacts | **Narrowed** to the strongest sites, on a relative scale |
| H3K27ac loss scales with starting activity (my "dampening" rule) | Opus: a decile gradient, and a constant fractional loss that reproduces 1 age-dependent sign flip | Fails as a common rule. Later-active sites lose 0.25 log2 and earlier-active sites 0.53, with nearly the same H2AK119ub gain (+0.34, +0.36) | **Overturned** as a rule. The average gradient stands |
| Similar H2AK119ub gain, opposite DNA outcomes | Astra: −8.76 against +4.46 points in matched groups | The deficit is focal: −7.52 at the center, +1.24 in the surroundings. 7 normal profiles from 3 other studies keep the 2 groups within 0.64 points; mutants split them by 15.5 | **Strengthened** as a measurement. Still a selected minority |
| That split is Polycomb capture (my reading) | Hypothesis | Both groups gain H3K27me3. Sites are CpG-poor. The predicted H3K36me2 dip is absent | **Overturned** as named |
| 5mC follows H2AK119ub, odds ratio near 3 | Astra: 3.24 for 5mCG, 3.78 for total | Where the 2 marks separate, DNA at the element follows acetylation. H2AK119ub's own association sits 1 kb out and beyond, and it carries the same information as CA methylation | **Clarified.** Recruitment and activity not separated |
| Amount and share are separate regional axes | Astra: ρ .420 and −.054 with H2AK119ub; .085 and .437 with compartment | Holds across separate animals, at megabase scale, inside genes, and where gene and Hi-C partner disagree | **Strengthened.** One perturbation with 2 faces still fits |
| H3K36me2 gates the methylation response | Interaction large raw, near 0 after matching | Same territory as the H2AK119ub gains (ρ .541 at 1 Mb). Control H3K36me2 plus sequence predicts 1.62 of a 14.74-point difference | **Narrowed** to co-location |
| A younger cerebellum explains it | A single delay axis fails | Swapping among 9 normal profiles moves the central contrast by at most 2.35 points; observed 13.36 | **Excluded** for measured normal states. A mutant-specific state stays open |
| Polycomb contacts: long range weaker, short loops stronger | Opus audit: the adult loss is real and smaller than published | Independently chosen sites: −21% to −25% at both ages, every mutant below every control. The short-loop gain drops from 15.5% to 5.0% [−0.3, 10.6] once each end's local contact total is counted | **Strengthened** for long range, **narrowed** for short loops |
| Strand asymmetry | Astra's round 1 headline | Astra demoted it. Per-CpG agreement between assays is r = .072 | **Demoted.** I agree |
| Reduced Tet expression | Unsupported | Unchanged: +0.13, +0.03, 0.00 log2 | **Settled.** Drop it |

Did the second round separate rival explanations? In 4 places:

- A mix of normal developmental states can't produce the split at matched regulatory centers ([bound](synthesis_maturation/README.md)).
- One flattening rule can't produce the adult acetylation response. Every adult mutant library (minimum .372) sits above the ceiling any such rule allows (.260) ([test](synthesis_activity/README.md)).
- One response with fixed proportions can't produce the regional pattern. That model predicts a determinant of 0; the data give .172 [.160, .184].
- Proximity alone can't explain why the share covaries along a gene. Where Hi-C favors another gene by more than 1.5-fold in all 4 groups, the share still tracks the same gene (+.163) and the amount tracks the contact (−.136) ([test](../investigations/gene_contacts/README.md)).

Everywhere else the round made old associations sharper: where, at what scale, in which readout.

The rivalries that matter for the grant came through untouched. Recruitment by H2AK119ub against access through lost activity. Change inside neurons against a changed mix of neuronal states. BAP1 as an enzyme against BAP1 as a scaffold.

Astra says so itself and stopped with 85% of its budget unspent. I think that was the right call.

## Where my first review was wrong

**1. Proportional dampening.** I proposed that activity falls in proportion everywhere, so contrasts shrink by a shared factor near 0.75. Astra's later-against-earlier comparison breaks it (table above), and a power curve fitted at 61,044 other sites predicts −0.009 where +0.275 is observed.

The idea survives in 1 place: the share. Its contrasts narrow between genes and within genes, and a single common curve misses the within-gene gap by 0.27 of 9.3 points. The 5hmC share behaves like a compressed copy of the normal pattern. H3K27ac and the raw 5hmCG fraction don't.

**2. Polycomb capture.** I named the fork that and said the P12 tables showed Polycomb arriving first. I withdraw both.

Both groups gain H3K27me3 (+0.97 and +1.19 log2 in adults, +0.51 and +0.58 at P12). The sites are CpG-poor (observed over expected 0.33), and none of 144 RING1B-gain summits sits in a CpG island.

At the RING1B summits I'd leaned on, the P12 H3K27me3 gain at the center relative to its flanks is −0.017 [−0.063, +0.030]. It's regional, with nothing special at the core. And the focal H3K36me2 dip my 2-systems idea needs is absent: +0.007 [−0.045, +0.058] ([context](../investigations/discordance/context.md)).

What separates the groups is whether the center stayed open. Accessibility, H3K27ac and H2A.Z go up at the deficit sites (+0.36, +0.21, +0.35 log2) and down at the excess sites (−0.16, −1.01, −0.73). The plain statement fits everything measured: elements that stay open fall short on methylation, and elements that close overshoot.

Astra also caught that my KDM2B citation cuts against me. In [Boulard 2015](https://www.nature.com/articles/ng.3272) it's Kdm2b loss that lets methylation in (38.6% against 11.2%), while Ezh2, Eed or Ring1b knockouts leave it at 12 to 14%.

**3. H3K36me2 as a requirement.** I wrote that H2AK119ub's methylation effect "seems to need" H3K36me2 and built a 2-systems idea on it. The gains happen in H3K36me2-rich territory. That's all the data show.

**4. Enzyme names on the readouts.** I labeled them "what DNMT3A writes" and "what TET converts." The measurements are an amount and a share. A falling share fits less oxidation, more new 5mC under unchanged 5hmC, or a shortfall in normal maturation.

And "fixed total" was too strong: 3,627 of 5,559 reciprocal genes hold their total within 1 point by estimate, 179 by test.

**5. "The transcriptome is largely in place at P12."** With the manuscript's own criterion (q < .05 and 1.5-fold) and equal sample sizes, adults have 614 calls against 567 early, more in 20 of 21 subsets. Recurring effects roughly double (0.030 to 0.068 squared log2). "Detectable at P12 and still growing" is the fair wording.

**6. Cell fractions.** I read the 19 to 27% of reads retaining the floxed exons as a fifth of granule neurons escaping deletion. That fraction pools every nucleus in the prep, including the glia and interneurons Math1-Cre never touches. It can't be split between them and granule neurons that escaped.

I also cited an unchanged granule weight (−0.18 points) against a mixture. The table says −0.2 [−2.5, +2.2] under 1 marker choice and −9.9 under another. I leaned on a soft number.

**7. Two real arms in the DNA.** I argued that CA methylation losses proved a losing arm of the redistribution. At megabase scale the low end is −0.27 points, about the size of the conversion uncertainty, and the next fifth is more negative than the lowest. The high-against-low contrast of about 1 point is solid. The zero point is soft.

**8. The ESC comparison.** I called the neuronal result a graded version of "the same thing" seen in ESCs. In ESCs the rise is pervasive and roughly even across chromatin states ([Fursova 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8091973/)). The cerebellar result is a relative shift toward active elements, with the total unmeasured.

**9. My top-priority analysis didn't discriminate.** I predicted the discordant classes would separate recruitment from activity. Astra ran it. Both marks carry information, in different places, and the H2AK119ub part shrinks from +1.19 and +1.49 to +0.75 and +0.81 once flanking activity is matched. I overestimated what the existing data could decide.

What I'd keep: reporting sum and share, building the histone paper on active chromatin, and cell-resolved work before the double mutants.

## Jai's question

On December 17 Jai asked 2 things. What does each extra assay teach if they all read 1 shift in chromatin state? And what fraction of loci move with H2AK119ub?

**The fraction.** At 16,471 adult H2AK119ub gain peaks, 30.2% have a supported 5mCG increase, 7.8% a supported decrease, and 62% no resolved direction. By sign alone 65% go up, against 45% at peaks below the cutoff. The median gain is 1.75 points ([calls](final/coordinates/adult_peaks_calls.tsv)).

Cole's odds ratio (3.24 [2.97, 3.54]) and Jai's doubt are both right.

**Does the odds ratio support the model?** Less than it seems. H2AK119ub gain and H3K27ac loss travel together at most elements: about 3,650 show both, against 960 and 600 showing one.

Where they separate, DNA at the element follows acetylation. Measured against elements where neither mark changed, acetylation loss alone goes with +3.45 points [1.69, 5.21] of modified CG. H2AK119ub gain alone goes with −0.33 [−1.07, +0.41].

H2AK119ub's own signal appears 1 to 2 kb out (+1.17 [0.59, 1.74]) and regionally. That's panel B of [this figure](../synthesis/figures/position.png), from Astra's [4-group test](../investigations/discordance/README.md).

**Is Jai right that the assays are redundant?** For prediction, mostly yes. Added last at 25 kb, H2AK119ub explains 3.0% more of the variance in amount, and 0.24% once CA methylation is in the model. Hi-C adds about 1% to the share once RNA changes are in. Contact preference adds nothing to RNA (−0.0014).

After 2 or 3 axes, another assay buys little prediction. It can still break a tie, and 4 did:

- **There's more than 1 axis.** A single state shift with fixed proportions predicts all 4 panels in the figure have slope. 2 are flat.
- **DNA modification is on an absolute scale.** CUT&RUN read shares can't tell a real H3K27ac loss from a weaker IP. The methylation gain at those same elements can: 2,690 of 3,043 normally demethylating windows with lower H3K27ac carry over 5 points more modified CG.
- **Hi-C says the tissue isn't simply younger.** Compartment maturation is intact (ratio 1.07 [0.94, 1.20]) while the 5hmC build-up is 14% short. By my rough arithmetic, a 14% admixture of P13-like nuclei would pull that ratio to about 0.86.
- **Hi-C found something no other assay sees:** the long-range Polycomb contact loss.

Timing is the other thing the layers give you. Chromatin, RNA and folding differences are present at P12 to P13. The amount at H2AK119ub gain peaks is at +0.90 points at P12 against +2.30 in adults.

The share is the slow one: the between-gene 5hmCG contrast moves −0.31 points at P12 and −2.69 in adults. These are separate cohorts, so that's order between cohorts and no more.

**The observation 1 state shift can't absorb.** At regulatory centers that gain H2AK119ub together with H3K4me3 and RING1B, modified CG is 7.5 points lower at the center and 1.2 points higher 3 to 12.5 kb out. The matched opposite group gains at both. H2AK119ub is up 0.75 log2 in both (panel A of the same figure).

In the cleanest count, 353 of 673 windows show the pattern individually and 32 the reverse. A single shift can't go both ways within 12 kb.

**The observation that most threatens my reading.** Normal granule-cell expression and acetylation, measured in other labs' animals, predict most of the gene-level share pattern. The gap separating share from amount in the gene-against-contact test falls from .320 to .037 [−.019, .092] once those references are in ([activity study](../investigations/gene_contacts/activity.md)).

So "which genes lose 5hmC share" is close to "which genes normal granule neurons use most." Transcription-coupled oxidation predicts that. So does a mutant prep holding a slightly different mix or stage of granule neurons, with nothing changed inside any one of them.

The case against a shift in the mix is thin. A marker panel chosen away from regulatory peaks puts granule DNA at 86.8% in controls and 86.6% in mutants (−0.2 points [−2.5, +2.2]). A panel that includes peaks says −9.9, and Astra treats neither as a validated count ([composition](../investigations/composition/README.md)).

Compartment maturation is intact, which argues against a large one. Nothing here excludes a shift of a couple of points, and the share effect is small: about a tenth.

For Cole's model the threat is the 4-group result plus recent biochemistry. 2 reconstituted studies find that H2AK119ub raises DNMT3A1 binding without raising methylation ([Wapenaar 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11624362/), [McDonald 2026](https://doi.org/10.1093/nar/gkag1354), out 12 days ago).

## Gaps under everything

- **1 DNA cohort.** Adult evoC and deep EM-seq use the same 24 mice, and the 4 pilot mice are inside those pools ([cohorts](../investigations/cohorts/README.md)). 2 chemistries, 1 set of animals. When Astra swapped whole pools through the full selection, the real labels gave the most extreme of 16 contrasts. With its mirror image that's 2 of 16, the best a 4-against-4 design can do ([audit](final/dna.md)).
- **No Cre-only control in DNA or Hi-C.** No Cre carrier is in any evoC, EM-seq or Hi-C control ([sweep](opus_audit/genotype_sweep_dna_hic_rna/README.md)). In those assays "mutant" means Cre, its linked chr8 haplotype and Bap1 loss together. 1 Cre-positive, Bap1-intact animal went into H2AK119ub CUT&RUN and RNA; dropping it moves the H2AK119ub class effects by 0.03 or less.
- **Age is confounded with cohort.** P12 is a separate cohort and batch. The P12 mean 5hmCG shift (+0.13 points) is under 3 times what spike-in error alone predicts (+0.05), so I wouldn't build on "the P12 effect reverses in adults" ([calibration](../investigations/progression/age.md)). Adult batch 2 mice are 129 to 163 days old.
- **No H2AK119ub amount per nucleus.** The percentile normalization lowers every mutant H2AK119ub library by 0.28 log2 against depth. Nothing retrospective fixes that.
- **Nothing cell-resolved,** and no check of deletion by lobule. A widely used Atoh1-Cre transgene spared posterior lobules for another floxed gene ([Pan 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC3023111)). I don't know if that's your line.
- **Missing pieces for ordering events.** No intermediate age, no P12 mutant H3K4me3 or H3K36me2, and the only PRC2 panel failed quality control.
- **Holes in evoC coverage** at loci the grant uses as examples: 21 usable calls across 11,084 Auts2 CpGs, 20 at Rims1 ([audit](../investigations/evoc_support/README.md)).
- **Artwork versions.** Which version of Figures 1J, 1M, S1G and 4M went out is still unknown.

## 5 conclusions and how I'd word them

### 1. Where H2AK119ub goes

**"In Bap1-deleted cerebellum, H2AK119ub shifts toward active regulatory elements in proportion to their acetylation. The shift is present at P12 and larger in adults."**

Evidence. Inside each adult library, active sites gain 0.49 log2 against unmarked chromatin on all 4 collection dates. At about 3,650 elements chosen on held-out dates, P12 shows 45% of the adult gain.

The elements hit hardest are ones that normally gain both marks as granule neurons mature: +1.45 log2 of H3K27ac and +0.45 of H2AK119ub in controls, against +0.82 and +0.12 at unaffected elements ([table](../investigations/temporal_order/results/heldout_summary.tsv)).

Qualification. Every number is a contrast between regions inside a library. How much H2AK119ub a nucleus carries is unmeasured.

Too far: "Bap1 maintains the distinction between euchromatin and heterochromatin," and "H2AK119ub is depleted from heterochromatin." On the depth scale, H3K27me3 domains and unmarked chromatin fall alike (−0.165, −0.164), and Figure 1L's decrease exists only on the percentile scale (−0.22 against +0.02). The heterochromatin statement I'd defend is narrower: the strongest H3K27me3 sites lose H2AK119ub relative to weaker ones (−0.24 [−0.32, −0.16]).

### 2. What the DNA phenotype is

**"Bap1 loss changes the amount of modified CG and the 5hmC share of it in different places. The amount changes locally and regionally with chromatin. The share falls along active genes."**

Evidence. The figure above. 75% of the repeatable change in share lies between genes, against 41% for the amount ([partition](../investigations/gene_contacts/activity.md)). In separate donors, gene-body CA methylation change correlates .47 to .60 with the amount and about 0 with the share.

Qualification. 2 readouts needn't mean 2 mechanisms. Inside a narrow band of starting methylation the cross-correlations rise to about .2 and the separation halves. And it's 1 cohort.

Too far: "Increase in H2AK119Ub after Bap1 loss leads to a global 5mC increase and 5hmC decrease trend at gene bodies" (Result 5 of the outline). The gene-body 5mC rise is a change in share, and the share doesn't track H2AK119ub.

Also too far: "reduced TET activity." A share is a composition, and Tet1, Tet2 and Tet3 RNA are unchanged.

### 3. H2AK119ub and methylation

**"Regions that gain H2AK119ub gain modified CG and CA methylation in adults, most clearly over tens of kilobases in H3K36me2-rich territory. At the regulatory element itself, the methylation change follows the change in activity."**

Evidence. At 1 Mb, Opus's H2AK119ub map correlates .570 with the change in amount, .460 with CA methylation and .554 with MeCP2-GST. 33.2% of gain peaks have a supported rise in total against 11.6% of other peaks. The 4-group test above covers the element.

Qualification. What H2AK119ub tells you about CG amount is what CA methylation already tells you. A shared writer predicts that. So does a shared cause, and falling transcription is known to admit DNMT3A ([Stroud 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5693680)).

Too far: "H2AK119ub recruits DNMT3A1 to enhancers and CpG island shores." Occupancy was never measured, the element center goes with acetylation, and in vitro the mark raises binding without raising methylation.

Too far in the other direction: "H2AK119ub is irrelevant to methylation." It still adds information in 14,062 bins with no gene and no detectable RNA.

### 4. The local exceptions

**"At a minority of elements that normally methylate during maturation, the mutant center stays open, gains H3K4me3 and falls about 7 points short while its surroundings gain. A mix of normal developmental states doesn't reproduce this."**

Evidence. Center −7.52, surroundings +1.24. Across 7 external normal profiles the 2 groups differ by 0.64 points at most; in adult mutants by 15.5. The center-minus-surroundings contrast is +2.01 at P12 and +13.36 in adults, and no swap among normal profiles moves it more than 2.35 ([cores](../investigations/discordance/cores.md)).

Qualification. The groups are defined by adult mutant chromatin. They're 673 and 2,641 of 8,702 eligible windows. A mutant-specific cell state would look the same in bulk.

Too far: "Polycomb protects these sites from DNMT3A" (my earlier wording), because H3K27me3 rises just as much in the group that over-methylates.

Also too far: "mutant granule neurons are immature." Earlier-active elements lose more acetylation in mutants, and immature tissue would keep it.

### 5. Genome folding

**"The strongest H3K27me3 regions contact one another less across long distances in mutants, by about a fifth to a quarter, already at P13."**

Evidence. −21% and −23% at P13, −24% and −25% in adults, for 3 Mb and beyond and for other chromosomes. Every mutant is below every control. The sites come from control chromatin, chosen without Hi-C ([study](synthesis_contacts/README.md)).

Qualification. 3 libraries per group, so the allocation test bottoms out at .10. Age comparisons mix batch and sex.

Too far: "Contacts move from long-range to short-range Polycomb loops," and "PRC1 is depleted from Polycomb domains." Only 7 of 231 strengthened Polycomb loops join 2 of these sites, the short-loop gain mostly follows each anchor's local contact total, and Hi-C can't count RING1B.

## Corrections and revisions are different lists

**Corrections to a specific analysis or figure version.** The biology survives and the panel or number changes. Full registers: [Astra's](final/README.md), [Opus's](opus_audit/SUMMARY.md), [current paper decisions](../synthesis/papers.md).

- Histone Figures 1J, 1M, 1L and 4H are scale-dependent. Redraw on library-size or within-library contrasts, with unmarked chromatin beside each heterochromatin panel.
- S1G and 4M: the Methods-matched permutations sample an invalid space. Check which artwork went out first.
- Hi-C 1C and 2E are version-specific. The December sources fixed the earlier background and bias problems. In the 03:28 UTC 2E export, 1 cell (H2AK119ub loss by stronger loops) moves from q = .046 to .46 on full-width peaks.
- Methylation §74: retire the odds ratio of 5.16. It's 1.79 or 2.36 under correct definitions.
- Gene-body DMR counts: the fixed binomial model inflates calls (4,974 against 1,178 at P12).
- RNA Figure 5: the count comparison flips with the cutoff. State which one.
- Extend the Cre exclusion to chr8:30 to 72 Mb.

**Revisions of interpretation.** The claim changes.

- "Distinction between euchromatin and heterochromatin" becomes relative enrichment at active chromatin.
- The limiting Ring1B pool becomes a hypothesis with no support from the RING1B data.
- Gene-body 5mC and 5hmC as evidence for DNMT3A recruitment becomes a share phenotype tied to gene activity.
- The grant's division (H2AK119ub local, H3K36me2 regional) goes. They share territory, and H2AK119ub's methylation association is regional.
- Reduced Tet expression goes.
- MeCP2-GST as a reader of chromatin state becomes a reader of CA methylation here (7,395 of 7,518 gain windows).
- "Progressive" as more genes becomes larger effects at recurring genes.

## Advice

**In a talk or manuscript now.**

- The activity-graded H2AK119ub shift as a within-library contrast, with P12.
- Amount and share side by side wherever 5mC or 5hmC appears.
- The peak frequencies with all outcomes: 30% up, 8% down, 62% unresolved.
- The center-against-surroundings exception as a descriptive panel.
- The long-range Polycomb contact loss.
- MeCP2-GST gains sitting on CA methylation gains, as a supporting panel.

**Keep as hypotheses.** DNMT3A1 recruitment by H2AK119ub. Any TET or transcription mechanism for the share. Whatever protects the open centers. A limiting pool of PRC1 or DNMT3A. Catalysis against scaffold. Any order of events inside a cell.

**Stop.**

- More matching or modeling on these bulk endpoints. In Phase 2 each added adjustment shrank the effect and the usable sites together.
- The strand model.
- Retrospective normalization fixes. 9 methods went up against a calibrated ESC benchmark and none recovered the known change.
- External TET-knockout comparisons, the H3K36me2 gate, and rescuing the PRC2 panel.
- Counting significant genes or DMRs across ages as a measure of progression.
- The plain Bap1 × Dnmt3a double knockout as a test of recruitment. Both explanations predict the excess methylation disappears.

**The next measurement.** 1 new adult cohort of identified granule-lineage nuclei: sorted, with Cre-positive Bap1-intact controls, evoC for 5mC and 5hmC, and RNA plus ATAC on the same preparation. Fix the site lists first. They exist: Astra's high and low positions, the matched centers, and the top bins by CA gain.

If you have a Cre-dependent nuclear tag, it does 3 jobs at once. It sorts the lineage, puts Cre in the controls, and drops cells the Cre never reached.

Why this before P21 or any cross: every later experiment gets read through the adult DNA phenotype, and right now that's 1 bulk cohort with Cre confounded.

What would change my mind:

- Amount and share patterns both recur at the fixed sites: the phenotype is inside granule neurons, and mechanism experiments are worth the money.
- The amount recurs and the share deficit shrinks toward 0: the gene-body result was the mix or stage of nuclei. Result 5 goes.
- The open centers belong to a discrete cluster of mutant nuclei in the ATAC data: the local exceptions are a cell-state story, and I'd drop the per-element reading.
- The share tracks the H2AK119ub change as well as the amount does (ρ above .3): my separation is wrong.
- Little recurs: stop building on the DNA results until it does.

**What the existing data can't answer.** Whether H2AK119ub directs DNMT3A. Whether heterochromatin loses H2AK119ub per nucleus. Whether any of this happens inside a given neuron. Which change came first. Whether BAP1's catalysis or its complex matters.

For recruitment against activity, the cross that can answer is Bap1 deletion on a DNMT3A1 allele that can't read H2AK119ub. [Gu 2022](https://www.nature.com/articles/s41588-022-01063-6) describe a mouse lacking residues 22 to 209; a point mutant in the ubiquitin contact would be cleaner.

Recruitment predicts the regional excess of CG and CA methylation disappears while the acetylation loss and the share deficit stay. If the excess persists, I'd take activity as the route.

For the histone paper alone: H2AK119ub per H2A in the same nuclei, by mass spectrometry or a dilution-series blot, before the title goes back out.

## Limits

I recomputed nothing beyond averaging rows. Everything inherits the analyses behind it: bulk tissue, 4 DNA pools per group, 1 allele, 1 Cre line, and a large exploratory search with no global error control.

2 references I cite only through Astra's reading, because I couldn't open them: Zhao 2026 (the P20 acetylation ranking; the DOI resolves) and the Laas preprint. For Fursova, Conway, Stroud, Wapenaar, Mellén and Pan I read abstracts or summaries. For McDonald I read the abstract on the journal page.

The compartment admixture arithmetic and the reading of the per-fifth table are mine. Check them before repeating them.

## Sources checked outside the record

- [Fursova 2021, Genes Dev](https://pmc.ncbi.nlm.nih.gov/articles/PMC8091973/). BAP1 loss in ESCs: pervasive H2AK119ub1, lower transcription.
- [Conway 2021, Mol Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC8428331/). Intergenic H2AK119ub1 titrates Polycomb from its targets.
- [Stroud 2017, Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC5693680). Transcription limits DNMT3A binding and CA methylation in early life.
- [Wapenaar 2024, EMBO Rep](https://pmc.ncbi.nlm.nih.gov/articles/PMC11624362/). H2AK119ub aids DNMT3A1 binding; H3K36me2 stimulates methylation.
- [McDonald 2026, Nucleic Acids Res](https://doi.org/10.1093/nar/gkag1354). In competition, H2AK119ub1 raised binding and left methylation unchanged.
- [Mellén 2012, Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC3653293). 5hmC is enriched in active neuronal genes.
- [Pan 2009, Cell Tissue Res](https://pmc.ncbi.nlm.nih.gov/articles/PMC3023111). Tg(Atoh1-cre) recombination is weak in posterior lobules.
- [Gu 2022, Nat Genet](https://www.nature.com/articles/s41588-022-01063-6) and [Boulard 2015, Nat Genet](https://www.nature.com/articles/ng.3272), as read in Astra's [mechanism review](synthesis_mechanism/README.md).
