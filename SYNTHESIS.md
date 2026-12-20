<!-- research/SYNTHESIS.md -->
# BAP1 loss changes DNA at two different scales

**Two parts of the same neuronal gene can give opposite answers about 5hmC.** At sites that gain H2AK119ub, the fraction of CGs carrying 5hmC rises on average. In the rest of those same genes it falls. Yet the *share of modified CG* present as 5hmC often falls in both places.

I think BAP1 normally helps developing neurons establish the right activity at individual regulatory elements and across the genes they use. When BAP1 is lost, the relative enrichment of H2AK119ub shifts toward active chromatin early. By adulthood, some of the largest transcriptional and DNA changes occur in genes that granule neurons normally use heavily. **The normal activity of a gene helps predict the chemical balance along its length. Local chromatin helps predict where that gene gains or loses modified DNA.** A third finding concerns how strongly repressed regions associate across long distances, already altered in young mice.

This changes how I would interpret the methylation paper. A rise in 5mCG at a gene body is weak evidence on its own for recruiting a methyltransferase. Even a full histone peak can average over different events at its center and on its flanks. I favor an altered developmental program with local differences in the acquisition or retention of modified DNA. I would keep direct H2AK119ub recognition by DNMT3A1 as a serious, testable part of that model.

[Figures and portable checks](synthesis/README.md) · [Manuscript decisions](synthesis/papers.md) · [Experimental priorities](#what-i-would-measure-next) · [Literature](literature/synthesis.md) · [Search history](memory/hypotheses.md#phase-2-biological-synthesis)

**Scope.** This is the second Astra investigation, following [the original study](FINDINGS.md), [its audit](reviews/final/README.md), [Opus’s completed study](OPUS_REPORT.md) and [Fable’s scientific review](reviews/FABLE_REVIEW.md). I use mutant minus control throughout. The Math1-Cre experiments measured bulk mouse cerebellar preparations enriched for granule nuclei. Each DNA group has four observed pools, three mice per pool. Adult evoC and deep EM-seq share all 24 mice. The two DNA batches each have one male and one female pool per genotype. Other assays have their own ages, animals and processing, with [some overlap](investigations/cohorts/README.md). These comparisons concern genomic responses in the sampled tissue. No independent Bap1-mutant neuronal DNA cohort was identified.

## A gain of 5hmCG can accompany a falling share

The lab was right to focus on opposing changes in 5mCG and 5hmCG. Where you look determines what that observation means.

Take 2,351 nonoverlapping protein-coding genes with at least ten well-observed CGs in adult H2AK119ub gain peaks and ten elsewhere in the gene. I used full peak intervals and identical covered CGs across samples within each region. No DNA significance threshold selected the genes.

| Adult mutant minus control, percentage points | In gain peaks | Other CGs in the same genes |
|---|---:|---:|
| Total modified CG | +1.72 | +0.41 |
| 5mCG | +1.36 | +1.77 |
| 5hmCG | +0.36 | −1.36 |

The difference in the 5hmCG response between the two parts was +0.005 points at P12 and +1.718 in adults. The **direct age difference is +1.713 [1.482, 1.944]** across observed pool contrasts. Most of the growing gap comes from the rest of the gene. [Measurements at both ages](reviews/synthesis_gene_check/results/development.tsv) · [Methods and other gene definitions](investigations/discordance/chemistry.md).

![Location of the 5hmCG difference and the two contributions to it](synthesis/figures/gene_chemistry.png)

[Vector figure](synthesis/figures/gene_chemistry.pdf) · [Age data](synthesis/data/gene_age.tsv) · [Chemical contributions](synthesis/data/gene_components.tsv)

The explanation starts with arithmetic. The measured fraction of CGs carrying 5hmC is the product of the total *classified* modified fraction and its 5hmCG share. In 2,237 genes with both shares measurable, the share falls by 2.39 points in the peaks and 1.89 elsewhere. In peaks, the increase in modified DNA more than offsets the falling share. Elsewhere it does little to offset it. A difference in local TET activity is unnecessary to explain the two signs.

The opposite signs recur in both adult batches at 502/2,351 genes, versus 61 with the reverse pattern. Both mixed patterns occur **less often** than random pairing at the observed frequencies would predict. In fact, the changes in share in peaks and elsewhere correlate positively across genes, ρ = .56 and .57 when the two parts use different DNA batches. [Independent counts and checks](reviews/synthesis_gene_check/README.md) · [Frequency comparison](reviews/synthesis_gene_check/results/recurrence.tsv).

The two parts also start far apart, at 37% versus 82% total modified CG in adult controls. Matching their starting chemistry in separate controls narrows the 5hmCG gap to about 0.7 point, with the inside sign now uncertain. Position, initial modification and the types of sites that remain comparable all matter. Neither a ratio nor a static fraction measures chemical flux.

## A gene boundary matters even when Hi-C points across it

I wanted to distinguish two explanations for the shared response. Perhaps it follows a transcription unit. Perhaps the two regions simply spend more time near one another.

The first check compared CGs at equal distances on either side of a gain peak. In 746 disjoint gene pairs the change in 5hmCG share at the peak correlated .387 with the same gene and .113 with the other gene. Exchanging the DNA batches gave .427 versus .161. [See the actual geometry at *Prep* and *Popdc3*](reviews/synthesis_gene_check/figures/mirror.pdf). The small subset where Hi-C favored the other gene was inconclusive.

So I tested the idea in a broader population, without selecting ubiquitin peaks. I took a 5 kb interval inside a coding gene and two others at the same distance on opposite sides. One stays within the gene, the other lies in a different gene. There were 311,244 such comparisons at 3,394 focal genes. I gave each focal gene equal weight and used different DNA batches for the focal position and its partners.

![Partner choice based on normal Hi-C and gene identity](synthesis/figures/contact_choice.png)

[Vector figure](synthesis/figures/contact_choice.pdf) · [All estimates](investigations/gene_contacts/README.md) · [Matching on both gene identities and distance](reviews/synthesis_partner_check/README.md)

The P13 control maps favor the other gene in 75,556 comparisons involving 1,938 focal genes. **Even there**, the change in 5hmCG share correlates more strongly along the same gene, .461 versus .221. Total modified CG shows little preference, .068 versus .085. The difference between those two advantages is +.256 [.214, .299] by chromosome omission. Using 5hmCG itself also favors the same gene.

A [critic asked whether the mutant actually retains that contact choice](reviews/synthesis_final_critique/assessment.md). I checked every library. At 14,300 comparisons in 449 genes, both genotypes at both ages favor the other gene by more than 1.5-fold. The same-gene advantage is +.163 for the share and −.136 for total, a difference of +.299 [.197, .401]. The individual prediction is modest. The same-gene partner is closer in 53.3% of comparisons for share and 47.4% for total. [Twelve-library check](investigations/gene_contacts/README.md#does-the-other-gene-still-have-more-contacts-in-mutants).

Contact preference carries information about both measurements. When a reviewer held both gene identities and the genomic distance fixed, the evidence that a *change in preferred partner* relates differently to the two readouts was inconclusive. Contact frequencies also vary with transcription and cell class. I would argue for **different degrees of continuity along genes**, and leave the mechanism of that continuity open. [Direct comparison](reviews/synthesis_partner_check/results/exact.tsv) · [Prior work on gene folding](literature/synthesis.md#genes-and-contact-neighborhoods).

## Much of the difference was predictable in normal neurons

The strongest challenge to a new gene-specific mechanism comes from **animals that never had the Bap1 deletion**.

In the comparison where young control contacts favor another gene by >1.5-fold and both genes differ strongly in normal adult granule-cell expression, the higher-expression partner loses 2.41 points of 5hmCG share. The lower-expression partner loses 0.62. The difference is −1.79 [−2.19, −1.39] across 424 focal genes. For total modification it is +0.21 [−0.03, +0.44]. Expression comes from [Sepp et al.](https://doi.org/10.1038/s41586-023-06884-x), independently of the lab’s samples. [Selection and all four pool differences](investigations/gene_contacts/activity.md#why-normal-expression-matters-when-the-other-gene-has-more-contacts).

I then asked how much of the partner ranking survived after removing what measurements of normal neurons could predict on chromosomes left out of the fit. In 592 focal genes with strong disagreement and complete references, the gap between the two advantages was +.320. With position, coverage and P12 control chemistry it was +.245. Adding normal granule RNA narrowed it to +.106. Adding local H3K27ac from [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2) instead gave +.115. Adding both and the other cell classes left **+.037 [−.019, .092]**. The two predictors work differently. RNA mostly accounts for the same-gene preference of the share. Local acetylation mostly accounts for the opposite tendency of the total. [Model comparison](investigations/gene_contacts/results/reference_comparisons.tsv).

This is why I favor differential susceptibility of ordinary neuronal programs. It also makes a shift in the abundance or recovery of the cells using those programs a serious competitor. The control profiles are informative without assuming that a chemical change spreads along a gene or through physical contacts.

![Cross-batch agreement within and between genes and the local reference comparison](synthesis/figures/gene_scale.png)

[Vector figure](synthesis/figures/gene_scale.pdf) · [Full analysis](investigations/gene_contacts/activity.md) · [Independent numerical reconstruction](synthesis/logs/isolated.log)

For 3,020 genes with at least six represented 5 kb regions, I split the agreement between DNA batches into differences between gene averages and differences among positions within genes. Gene averages carry 75% of the cross-batch covariance for 5hmCG share and 41% for total. The difference is 33.8 points [31.3, 36.3]. Both estimates use exactly the same intervals. [Alternate lengths and weights](investigations/gene_contacts/results/anatomy.tsv).

Within genes, the late normal granule H3K27ac profile identifies positions with greater gains in total modification. The high versus low fifths differ by +1.72 points. The gap is positive in 2,109/2,922 genes and above a point in 1,427. It falls close to zero in tight matches on initial DNA. Only 468 or 490 genes still qualify, and the acetylation difference shrinks by about two-thirds. Normal activity identifies the susceptible sites better than these data identify an independent effect of the mark. [Same-gene comparisons](investigations/gene_contacts/results/local_checks.tsv).

I recounted all 14 adult nuclear RNA libraries at 5 kb. The distinction persists at this common resolution. Local control RNA predicts little of the *within-gene* variation in total after accounting for position, coverage and young control DNA. Independent granule H3K27ac profiles improve prediction by .152 and .164 in the two batches. Gene-averaged control RNA is informative for the *between-gene* shift in 5hmCG share. [Scores and controls for RNA coverage](investigations/gene_contacts/activity.md#put-the-measurements-on-the-same-grid).

## Where the ubiquitin hypothesis works

Opus changed my view of the best starting observation. The strong conclusion from CUT&RUN is **relative enrichment at active sites**. Adult H2AK119ub shifts by +0.49 log₂ at active elements relative to the residual unmarked regions, with the same direction on all four dates. The relative increase is greatest near strongly acetylated elements. At sites selected for adult ubiquitin gain and acetylation loss, young mice already show about 45% and 34% of the corresponding held-out adult changes. [Opus’s evidence](OPUS_REPORT.md) · [Date splits](investigations/temporal_order/results/heldout_summary.tsv).

A uniform loss of activity would make a convenient explanation. Opus showed how shrinking an existing early-versus-late contrast could even produce a sign reversal with age. But in a different, externally defined set, the adult acetylation gap **widens**. No order-preserving compression of any observed control profile could raise the later-to-earlier log₂ ratio past .260. Every mutant exceeds that value, with a minimum of .372. The weakest sites go the other way. That rejects a particular model of the observed profiles. Different cell contributions and measurement error remain possible. [Figure](reviews/synthesis_activity/figures/history.pdf) · [Proof, independent solution and checks](reviews/synthesis_activity/README.md).

### Regional agreement

At full adult H2AK119ub gain peaks, 5,466/16,471 show a supported increase in total modification versus 2,219/19,085 peaks below the histone cutoff. The odds ratio is 3.78 [3.38, 4.22] at q < .05. Positive point estimates are more common, 12,134/16,471 versus 9,126/19,085. The corresponding significant **5mCG** increases are 4,967/16,471 versus 2,243/19,085. The association at ubiquitin losses is weaker. [What the lab's reported odds ratio measured](FINDINGS.md#peak-frequencies) · [Corrected calls](reviews/final/coordinates/adult_peaks_calls.tsv).

In 86,553 regions of 25 kb, the change in H2AK119ub rank correlates .423 with total modified CG and −.055 with 5hmCG share. The Hi-C compartment score change gives .083 and .438. A positive score change means movement toward A and need not cross zero. This is a refinement of [Astra’s earlier observation](investigations/contacts/cg_response.md) with new integer counts. It also connects [Opus’s megabase map](investigations/discordance/regional.md) to the DNA response.

A [direct test in separate animals](reviews/synthesis_region_check/README.md) rejects a single linear response with fixed proportions across loci. The distinction is incomplete. At the largest increases of protected CAC, total CG often rises while the share falls. At 25 kb adding the two ubiquitin responses after the other marks, activity and PC1 improves prediction of total by .0299 of observed variance. With the concurrent CAC change included the increment is .0024. Separate male and female DNA comparisons give weaker attenuation. The overlap suggests a shared influence on different cytosine contexts. The two chemistries alone cannot identify the enzyme.

### Local exceptions

![Two separate tests of where DNA modification changes](synthesis/figures/position.png)

[Vector figure](synthesis/figures/position.pdf) · [Original quantities and pools](synthesis/data/position.tsv) · [Peak definitions and code](investigations/discordance/reproduce.md)

**Fable suggested finding sites where acetylation and ubiquitin disagree.** In panel B I tested that prediction in 13,221 eligible adult control acetylation peaks. I used separate collection dates to select, balance and check the histone differences. The labels denote larger and smaller relative responses. None of the groups is an experimental arm.

When acetylation falls, the additional total modified CG at the accessible center is +3.45 or +3.51 points, depending on the ubiquitin response. For a larger ubiquitin gain at similar acetylation change, the corresponding values are −0.33 and −0.26 centrally, then +1.17 and +1.21 at 1–2 kb. **My prediction that ubiquitin would dominate farther out failed.** Acetylation loss still tracks total modification there. [Four groups, effective sample sizes and counterexamples](investigations/discordance/README.md).

Measuring activity separately in each band greatly reduces the distinction between the center and flanks for the whole-peak ubiquitin predictor. On chromosomes withheld from prediction, local acetylation and accessibility improve the estimate at all three distances. The extra information from ubiquitin is clearest in the outer DNA. Seven of twelve regional attempts to correct for collection noise give incompatible covariance estimates. An activity-driven explanation remains viable. [Measurement error and location](investigations/discordance/precision.md).

**Panel A starts from normal development.** It uses a different set of sites, where modified CG ordinarily rises. Two groups matched on normal DNA and measured H2AK119ub increase have opposite adult outcomes. At centers gaining H3K4me3 and RING1B, total modified CG falls 7.52 points relative to controls even though surrounding DNA gains 1.24. A 25 kb average of +0.27 largely hides the deficit. At centers losing H3K27ac, total rises by 7.29 points and the outer DNA gains 2.88.

In the first independent-control screen, 353/673 sites with the H3K4me3 and RING1B pattern show the central decrease and outer increase, compared with 32 in reverse. Both sexes agree separately at 253 versus 9. This is a selected minority of 8,702 normally gaining windows with a large ubiquitin increase. Without requiring the increase, the center deficit persists while the neighborhood gain disappears. Adjusting for additional mutant chromatin can leave both groups below control. [Support, controls and the tighter matches](investigations/discordance/cores.md).

## Which explanations survive?

### A younger cerebellum is an incomplete explanation

Normal age matters. In the first Astra study, a disjoint-control calculation found that nearly half of the repeatable variation in the 25 kb **share** response lined up with the ordinary developmental difference, in the opposite direction. For the classified **sum** only about 1% did. [Effects, denominators and sampling model](investigations/progression/age.md).

But normal age profiles preserve a similarity that Bap1 loss breaks. The two center groups in panel A differ by −0.64 to +0.16 points across seven profiles from three other studies, from precursors through aged cerebellum. Those profiles did not enter the match. On this common set of CGs, the difference is +0.52 in lab adult controls and **+15.54 in adult mutants**.

Subtracting the corresponding difference in outer DNA gives a genotype contrast of +2.01 at P12 and +13.36 in adults. Any substitution among those seven normal profiles and two lab control profiles, with a common mixture across positions, can move that contrast by at most 2.35 points. [Reference figure](reviews/synthesis_maturation/figures/normal_gap.pdf) · [Derivation and sensitivity to other cell types](reviews/synthesis_maturation/README.md).

I would reject a common delay among these measured normal states as a complete account. I would keep altered cell representation, regional sampling, incomplete recombination and a mutant-specific cell state in contention. Adding more cell classes rapidly costs genomic coverage. The same bound is inconclusive in the larger cell atlas and at a separate RING1B selection. Retained floxed-exon reads are not a cell count.

### Recognition, productive methylation and removal are different steps

The grant’s recognition hypothesis has a sound biochemical basis. [Gu et al.](https://doi.org/10.1038/s41588-022-01063-6) establish an important role for the long DNMT3A isoform in postnatal cortex. [Wapenaar et al.](https://doi.org/10.1038/s44319-024-00306-3) separate binding to H2AK119ub from catalytic stimulation by H3K36me2. In [McDonald et al.’s competing-substrate assay](https://doi.org/10.1093/nar/gkag1354), full-length DNMT3A1 showed little preference for methylating the ubiquitinated substrate. The exact preparation matters.

This offers a possible explanation for the local exceptions. A factor-occupied, accessible center with more H3K4me3 could remain relatively refractory to methylation while its neighborhood gains. Alternatively, persistent unmethylated CpGs could attract the very factors we see there. I would not call this Polycomb capture yet. H3K27me3 rises in both groups. A sustained focal H3K36me2 deficit was predicted but absent in the adult measurements. There is no corresponding early H3K4me3 or H3K36me2 genotype comparison here. [Tests on the same centers](investigations/discordance/context.md) · [Opposing molecular evidence](reviews/synthesis_mechanism/README.md).

The evidence also weakens a strict division between a local ubiquitin mechanism and a separate regional H3K36me2 mechanism. Their high-signal territories overlap. The apparent interaction with protected CAC is large in the extremes but approaches zero under extensive matching, with much less support. [All matching choices](investigations/contacts/k36.md).

I find reduced Tet transcription an unpersuasive explanation. The adult genotype estimates for *Tet1*, *Tet2* and *Tet3* are all near zero or positive in both RNA analyses. A fall in the oxidized share could reflect altered production, turnover, newly methylated substrate, or the cells sampled. Transcription is a strong correlate. [The RNA estimates](FINDINGS.md#is-there-an-rna-explanation-for-the-5hmc-decrease) cannot identify a TET rate.

### Repressed chromatin has a distinct early phenotype

The 430 strongest H3K27me3 windows, chosen from adult control chromatin without requiring Hi-C detection, contact one another less preferentially in mutants. After accounting for how often each site contacts potential partners at the relevant distance, the deficit is **21% at P13 and 24% in adults at ≥3 Mb** and **23% and 25% across chromosomes**. Every mutant lies below every control in each distant comparison. Three libraries per genotype leave a minimum two-sided allocation probability of .10. The difference between ages is uncertain.

This can coexist with stronger short loops. Just 7/231 eligible strengthened Polycomb pairs in the revised lab table join two of these strongest sites. At 437 nearby pairs nominated at P13, the adult increase of 15.5% relative to distance alone falls to 5.0% [−0.3, 10.6] after accounting for each endpoint’s local contact total. [All twelve library measurements and comparison sets](reviews/synthesis_contacts/README.md) · [Vector figure](reviews/synthesis_contacts/figures/preference.pdf).

In the 427 strongest windows with DNA coverage, adult 5mCG falls 0.83 point and 5hmCG rises 0.91. Average total changes by just +0.09 [−0.35, +0.54]. A strong folding phenotype can occur in a class with little mean change in total. This is a comparison of populations, not a link between each lost contact and a particular cytosine. [Chromatin and DNA on these coordinates](investigations/discordance/regional.md#what-about-the-sites-that-lose-long-range-contacts).

I would take the folding result seriously while withholding claims of absolute depletion. The lab’s percentile normalization shifts adult mutant H2AK119ub by −0.276 log₂ relative to depth. A global factor cancels in within-library ratios. RING1B gain at ubiquitin gains is better supported than RING1B loss at Hox. No available scale establishes a movement of a limiting pool from one site to another. [Opus audit](reviews/opus_audit/SUMMARY.md) · [Cole’s notes on recovery](memory/pi_notes.md) · [Other explanations for folding](reviews/synthesis_contacts/literature.md).

## What changed since the first investigation?

* **I would lead with the two scales, ahead of strand asymmetry.** The original matched-site study established opposite DNA outcomes at similar measured ubiquitin gain. The new result shows where those outcomes sit within larger regions and why an average over a gene can tell a different chemical story. The strand result is valuable. Its mean recurs in two chemistries, yet the per-CpG correlation of changes is .072 and a proportional model accounts for much of the aggregate decline. Exchanging 5mCG for 5hmCG on a strand cannot by itself narrow the difference in *total* modification between strands. [Predictions and limitations](FINDINGS.md#strand-evidence).
* **Opus made the distinction between relative redistribution and absolute depletion unavoidable.** I would emphasize the reproducible gradient toward active loci and the early change in long-distance contact preference. I would drop any claim that a constant degree of dampening explains the full developmental response.
* **Fable’s separation of activity, modified amount and chemical balance was productive.** I would name these measurements before naming enzymes. I disagree with treating the total as a measure of DNMT3A output, the share as TET conversion or the focal exception as proven Polycomb protection. [Fable’s standalone reading](reviews/FABLE_REVIEW.md) followed [its earlier consultations](reviews/opus_fable/README.md). These opinions did not add independent biological data.
* **For the manuscripts**, report total and share beside the individual CG forms, retain the measured spatial contrast, and treat protected non-CG as supporting evidence. MeCP2-GST gain accompanies greater protected CAC in 7,395/7,518 measured adult gain windows, including 623/634 with no reference CpG in the window. The recombinant assay cannot establish endogenous occupancy. [Evidence on the reagent](investigations/noncg/README.md) · [Specific decisions for the histone, methylation and current Hi-C drafts](synthesis/papers.md).

## What I would measure next

**My first choice is an intermediate developmental comparison in identified granule-lineage nuclei, around P21, with the two existing ages as anchors.** I would prioritize enough independent mice to compare matched differentiation states, and preserve the ability to recognize recombined cells. I would link RNA and accessibility to measurements that resolve both forms of modified CG in corresponding preparations. The most useful positions are already fixed. [Matched centers](investigations/discordance/cores.md) · [Paired genes](reviews/synthesis_gene_check/README.md) · [Contact-disagreement regions](investigations/gene_contacts/README.md).

* If changing the mixture of normal states reproduces the bulk response and both the core split and gene-associated share difference disappear within states, I would substantially revise the within-neuron interpretation.
* If the core difference recurs within comparable states and accessibility or H3K4me3 separates first, I would favor a local change in regulatory occupancy or the chromatin substrate. An earlier DNA difference would give feedback to chromatin greater weight. Cross-sectional ordering still cannot prove a causal chain.
* For the grant’s specific recruitment claim, the discriminating evidence would be a change in DNMT3A1 occupancy during acquisition **and** selective loss of the excess DNA response when recognition of ubiquitinated nucleosomes is impaired, with basal function and activity differences preserved. An enzyme knockout alone tests dependence. It could suppress both a direct reader mechanism and an activity-mediated one. Occupancy without a DNA gain would separate binding from productive modification. [Which perturbations are informative](reviews/synthesis_mechanism/evidence.md).

For the histone paper alone I would prioritize a quantitative measure of H2AK119ub relative to total H2A in comparable nuclei and a recovery-aware calibration. For the biological program the larger uncertainty is which changes occur inside the same developing neuron. Further fitting of the current bulk endpoints is unlikely to settle that question.

## Evidence and limitations

This was an extensive exploratory search. The [registry](memory/hypotheses.md#phase-2-biological-synthesis) records what I knew before each analysis and which comparisons followed promising results. Chromosome intervals describe sensitivity to the genomic population with these samples fixed. Pool and library intervals address observed biological variation separately. Neither includes the full cost of selection. Agreement between independent implementations, opposite DNA batches, other chemistries and unperturbed reference animals answers four different questions. None substitutes for another Bap1 cohort. The Emx1 forebrain phenotype is a separate system.

[Reproduce Phase 2](synthesis/README.md) · [Inputs](manifests/inputs.tsv) · [Prior studies](REPRODUCE.md) · [Independent assessments](memory/delegates.md#phase-2-initial-focused-checks) · [First restricted critique](reviews/synthesis_critique/assessment.md) · [Final critique and my response](reviews/synthesis_final_critique/assessment.md). The requested 5.5 route returned both new restricted reviews from Opus 4.8. Opus’s earlier 5.5 investigation and its closing audit remain separate.
