<!-- research/reviews/FABLE_REVIEW.md -->
# One lesion, three records: an independent reading of the Bap1 data

**Fable 5.2 review, December 20, 2026.** For Zara Alibhai and Cole Ferguson, and for Astra's next session.

I read the goals and lab context, both manuscripts, [Astra's report](../FINDINGS.md) and [hypothesis register](../memory/hypotheses.md), [Opus's report](../OPUS_REPORT.md) and [audit](opus_audit/SUMMARY.md), and the individual investigations behind every claim I lean on. I had read-only access and ran no computation. Numbers come from the linked files. Where I reinterpret someone's result, I say so.

One disclosure. Fable 5.2 advised Opus during its run ([13 consultations](opus_fable/README.md)), so my agreement with Opus on normalization is no independent check. This review is a separate reading of the full record.

## The short version

I think these data describe **one early lesion, three separate records of it, and one fork**.

**The lesion.** Without BAP1, H2AK119ub builds up on nucleosomes around active regulatory elements, in proportion to how active each element is. It's there at P12.

**Record 1, activity.** Acetylation, accessibility and RNA fall at the same elements, again in proportion to their activity. This record is local and early. Its signature is a flatter regulatory profile: contrasts between classes of elements shrink by roughly a fifth to a third at both ages.

**Record 2, what DNMT3A writes.** Total modified CG and non-CG methylation rise and fall with the regional change in H2AK119ub, mainly inside H3K36me2-rich territory. This record is regional (tens of kilobases and up), it's what MeCP2-GST detects, and it's almost entirely an adult phenotype.

**Record 3, what TET converts.** The share of modified CG present as 5hmC follows transcription and compartment. It has almost no relationship to the H2AK119ub change.

**The fork.** At CpG-rich elements that maturing granule neurons normally shut down and methylate, the mutant ends up with a Polycomb-like state: RING1B and H3K27me3 around the site, H3K4me3 and accessibility at its center, and DNA that never gets fully methylated.

Most of the apparent conflicts in the project come from reading entries from different records as if one process wrote them. A locus needs three coordinates: how much H2AK119ub its neighborhood gained, what happened to its activity, and whether Polycomb captured it.

Three things follow that I'd want you to hear first.

1. Your DNMT3A hypothesis fares best at the regional scale and in non-CG methylation. At individual enhancers and CpG-rich sites, the sign of the methylation change follows local activity or Polycomb capture. The grant assigns H2AK119ub to local regulatory elements and H3K36me2 to broad regions. The data suggest H2AK119ub's methylation effect is itself broad, and seems to need H3K36me2.
2. "5mC up, 5hmC down" in gene bodies is mostly record 3. The sum barely moves, the shift tracks RNA, and your own EM-seq table shows gene-body CG and CH changes are nearly uncorrelated (Spearman 0.11). I wouldn't present it as evidence for DNMT3A recruitment.
3. The heterochromatin half of "blurring the distinction" has no support on an absolute scale yet (Opus's main result, which I think is right). I'd build the histone paper around active chromatin.

How sure am I? The observations under each record are well supported as genomic associations in bulk tissue. That one lesion causes all three is a hypothesis. The fork's mechanism is a hypothesis with good precedent. Everything rests on 1 allele, 1 Cre line and 4 DNA pools per group, so I flag the tests that could break it.

| | Record 1: activity | Record 2: DNMT3A product | Record 3: TET conversion | Fork: Polycomb capture |
|---|---|---|---|---|
| Read out by | H3K27ac, ATAC, nuclear RNA, active-hub contacts | 5mCG + 5hmCG total, CAC methylation, MeCP2-GST | 5hmCG as a share of modified CG | RING1B, H3K27me3, H3K4me3, missing CG methylation |
| Follows | the element's own control activity | regional H2AK119ub change, in H3K36me2-high territory | RNA and compartment change | CpG-rich elements being decommissioned |
| Scale | element, about 1 to 3 kb | 25 kb to megabases | gene bodies, domains, element flanks | a focal core inside a broader Polycomb gain |
| At P12 | a third to a half of adult size; long-gene RNA contrast 81% | small (MeCP2-GST at most 8 to 13% of adult) | small (long-gene share contrast 14%) | chromatin already different, DNA unchanged |
| One number | H2AK119ub gain rises +0.08 to +0.46 log2 across deciles of control H3K27ac | ρ = .420 with H2AK119ub change, −.054 for the share | ρ = .437 with compartment change, .085 for the total | 27.1 points gained in controls, 12.8 in mutants |

## Strongest evidence for and against

**For.**

- Two nearly orthogonal axes at 25 kb, measured in different animals: H2AK119ub change goes with the total, compartment change goes with the share, and the two chromatin changes correlate at .069 ([contact analysis](../investigations/contacts/cg_response.md), [figure](../investigations/contacts/figures/cg_axes.pdf)).
- Long genes with the same H2AK119ub change but different RNA loss differ in share and hardly at all in sum ([long genes](../investigations/long_genes/README.md)).
- CAC methylation and MeCP2-GST move with H2AK119ub in both directions, in a different assay and different animals, and only in adults ([H3K36me2 grid](../investigations/contacts/k36.md), [non-CG study](../investigations/noncg/README.md)).
- The activity-graded lesion holds inside every library on every collection date, and a constant fractional loss predicts the age-dependent sign flip ([Opus](../investigations/ub_composition/README.md), [timing audit](opus_audit/astra_timing/README.md)).
- At matched H2AK119ub gain the methylation sign follows accessibility, and at the fork sites the chromatin differs at P12 before the DNA does.

**Against.**

- Record 2 could be record 1 in disguise. Less activity lets DNMT3A in ([Stroud 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5693680)), and CAC has never been conditioned on the activity change. The specific H3K36me2 interaction also fades after heavy matching.
- At 2 to 5 kb the side of an element with more H2AK119ub gain has less 5mCG. So the "tide" only shows at a scale where many things covary.
- Proportional dampening fails in 3 specific comparisons (listed under record 1).
- The fork could be a subpopulation of arrested cells, or the arrow could run from DNA to Polycomb.
- The per-nucleus amount of H2AK119ub is unknown, and there's no second Bap1 cohort for any DNA result.

## What Opus actually completed

Opus's continuation is finished. The primary session ran from 09:53 to 23:19 UTC on December 19 and the transcript was exported at 00:52 UTC on December 20 ([handoff](../OPUS_HANDOFF.md), [transcript](../opus-transcript.md)). The handoff reports no running jobs. I can't inspect processes from here.

The interrupted earlier attempt I can find is a preflight session at 09:47 UTC (session `f6743861` under `work/claude`). It holds configuration commands and a Slack test, and the user stopped it. It did no science. Sub-agents were also paused by a usage limit from about 17:00 to 19:20 UTC and then resumed.

**Completed, each with a second-agent check inside the same model family.**

- The lab's percentile normalization puts one offset per mark on every mutant library: H2AK119ub −0.276 log2, H3K27ac +0.152, H3K27me3 +0.236.
- Inside a library, H2AK119ub shifts toward active elements in proportion to their acetylation, and H3K27ac falls there. At P12, 45% of the H2AK119ub gain and 33.5% of the H3K27ac loss are present.
- H3K27me3 rises regionally at active sites, tied about equally to H2AK119ub gain and to H3K27ac loss.
- MeCP2-GST peak gains far outnumber losses on 6 scales. The young effect is bounded at 8 to 13% of adult.
- A reproducible megabase pattern of H2AK119ub share.
- Sample checks: 68 of 68 DNA, Hi-C and RNA libraries carry their labelled genotype. One ATAC mutant is diluted and 2 early H2A.Z libraries are swapped.
- A closing audit of 38 lab and Astra analysis units, with panel-level consequences for the manuscripts ([summary](opus_audit/SUMMARY.md)).

**Tested, with a negative answer.** No retrospective normalization recovers a calibrated global change; the lab rule recovers about 4% of a known rise in ESC data. E. coli carry-over can't calibrate either.

**Withdrawn by Opus itself.** RING1B loss at Hox and in domains as a Bap1 effect. An H2AK119ub-specific reading of the H3K27me3 gain. An independent link between the megabase map and RNA. Two same-day claims about sample genotypes.

**Not done, or not answerable from current data.**

- The per-nucleus amount of H2AK119ub and H3K27me3.
- Whether PRC2 follows H2AK119ub. The only PRC2 panel (260522) failed a pre-stated quality gate and no contrast was computed ([PRC2 panel](../investigations/prc2_panel/README.md)).
- Which artwork version each manuscript panel uses. The Figure 1J/1M notebook isn't on EC2, so that consequence is inferred.
- Small loose ends. The [audit register](opus_audit/README.md) still lists "Wave 4 (planned)" although those units appear in it as finished. A stale PID file from a verifier job remains (`opus_audit/pile_regional.pid`). Cre-artifact regions stayed labelled as quiet chromatin, with a quantified effect of at most 0.021. None of these looks like unfinished science.

Opus's "verified" means a second agent of the same model re-derived the number. That checks arithmetic. It adds no animals.

## The lesion: H2AK119ub piles up where activity is

Opus's activity-graded result is the finding I'd put at the center of the discussion ([figure](../investigations/ub_composition/figures/ub_composition_main.pdf)).

- Inside each adult library, the H2AK119ub share at control active elements rises relative to unmarked chromatin by 0.49 log2, on all 4 collection dates. A contrast between two classes within one library doesn't depend on normalization.
- The gain climbs from +0.08 in the lowest decile of control H3K27ac to +0.46 in the highest. The H3K27ac loss climbs with it, −0.12 to −0.42 ([level strata](../investigations/temporal_order/results/level_strata.tsv)).
- The gain sits on nucleosomes and peaks 1 to 2 kb from the accessible summit (+0.48), with less at the summit itself (+0.25) ([summit zones](../investigations/temporal_order/results/summit_zone_effects.tsv)). That argues against an open-chromatin cutting artifact.
- At about 3,650 elements chosen for the adult pattern on held-out dates, P12 animals show 45% of the H2AK119ub gain and 33.5% of the H3K27ac loss ([held-out summary](../investigations/temporal_order/results/heldout_summary.tsv)).
- At megabase scale the gains fall in gene-poor regions holding long neuronal genes such as Cadm2, Kcnip4, Pcdh9 and Epha5. Maps from single dates agree at r 0.91 to 0.96.

This matches PR-DUB elsewhere. In ESCs, BAP1 loss raises H2AK119ub across the genome and lowers transcription ([Fursova 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8091973/), [Conway 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8428331/)). In cell lines BAP1 opposes PRC1 at active genes ([Campagne 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6341105), [Kolovos 2020](https://genome.cshlp.org/content/30/8/1119)) and supports MLL3 at enhancers ([Wang 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6055231)). In oocytes it protects broad H3K27ac, especially in gene-poor regions, from Polycomb ([2025 preprint](https://www.biorxiv.org/content/10.1101/2025.07.24.666633.full.pdf)). The neuron result is a graded, in vivo version of the same thing.

**Established:** the relative shift toward active elements, its grading by activity, its presence at P12.

**Open:** the absolute scale. Total H2AK119ub could be flat with real losses elsewhere, or up about 12% with nothing lost. Whether H2AK119ub itself lowers activity, or loss of BAP1 as a scaffold does, is also open. The null allele can't separate them, as your Limitations section says.

## Record 1: activity falls in proportion, so contrasts shrink

A loss that scales with activity hits strong elements harder than weak ones. The profile flattens. I think several of Astra's "direction depends on age" results are this one rule applied to different baselines.

The clearest case. In P12 controls, early-active sites carry more H3K27ac than late-active sites. In adults it's the reverse. Mutants have a higher late-to-early ratio at P12 (+0.352 log2) and a lower one in adults (−0.508) ([development](../investigations/development/README.md)). Opus's audit showed that a constant fractional loss of the separation predicts the flip and its size: predicted interaction −0.98, observed −0.87, with the fraction lost at 0.22 for P12 and 0.25 for adults after background subtraction ([timing audit](opus_audit/astra_timing/README.md)).

A similar number keeps turning up in assays run on different animals.

| Contrast between classes of regions | Share of the control contrast kept in mutants | Source |
|---|---:|---|
| Late vs early H3K27ac, P12 and adult | 0.69 and 0.82 | [timing audit](opus_audit/astra_timing/README.md) |
| Developmental 5hmCG separation, matched megabase regions | 0.72 | [architecture](../investigations/architecture/README.md) |
| Developmental 5mCG separation, same regions | 0.64 | same |
| Long vs near cis contacts, same regions | 0.77 | same |
| 5hmCG share against normal maturation, 25 kb (slope −0.18) | 0.82 | [age projection](../investigations/progression/age.md) |
| Compartment PC1, same megabase regions | 1.07 | [architecture](../investigations/architecture/README.md) |
| Developmental strengthening of enhancer-dense hubs | 1.00 | [trans contacts](../investigations/nuclear/trans.md) |

I read this as suggestive. A shared factor near 0.75 across histone, DNA and contact measurements is what a proportional loss would give. It's also what a 20 to 25% admixture of cells with a flat profile would give, which is why the mixture alternative needs a direct test. Compartments and hub strengthening don't compress, so a single dilution factor can't be the whole story under either reading. The rows also use different regions and estimators, so treat the coincidence as a prompt.

Record 1 is early.

- At the canonical elements a third to a half of the adult change is present at P12.
- The long-gene RNA contrast is −0.213 log2 at P12 against −0.264 in adults, 81% ([register, 17:37 entry](../memory/hypotheses.md)).
- Enhancer-dense regions prefer each other 6.4% less at P13 and 6.6% less in adults, with the same developmental strengthening (+54.5% and +54.1%).
- At equal sample size the number of differentially expressed genes is about the same at both ages: 1,099 early, 884 to 1,091 adult at q < .05 ([RNA audit](final/rna/README.md)). What grows is the size of recurring changes.

The RNA changes resemble Brd4 depletion more than Etv1 depletion (partial correlations .139 and .018). That fits a general loss of acetylation-dependent output better than loss of one factor.

Where the rule fails:

- Within mature granule-cell sites, the P63-to-P14 acetylation ratio isn't reduced (+0.109) ([lineage](../investigations/lineage/README.md)).
- Ranking sites by the sorted-cell P10-to-P20 change gives positive acetylation effects at both ages, moving away from zero in adults ([history](../investigations/nuclear/history.md)).
- At 69 elements most accessible in P63 granule cells versus 1,769 more accessible in every earlier state, the mutant ratio rises 1.66-fold ([state mixture](../investigations/state_mixture/README.md)).

So proportional dampening is a first-order description with real structure left over. I haven't found the direct test in the record: genotype effect plotted against the control level of the same element at the same age, with held-out controls. It's cheap and it would show whether one curve fits both ages.

## Record 2: the DNMT3A record follows H2AK119ub regionally

This is where the lab's hypothesis has its best support. I think it's been undersold because it lives in a supporting analysis.

Across 87,797 adult 25 kb bins, the change in H2AK119ub correlates with the change in total modified CG at ρ = .420 and with the 5hmC share at −.054. The change in compartment score does the opposite: .085 with the total, .437 with the share ([contact analysis](../investigations/contacts/cg_response.md)).

Non-CG methylation moves with the first axis. High versus low H2AK119ub change gives 2.38 points more CAC methylation by EM-seq and 2.13 by WGBS, with the CC control near zero. CAC is a cleaner DNMT3A readout than CG. DNMT3A is the only enzyme writing it in postmitotic neurons, and factor footprints and TET shape it far less.

H3K36me2 gates it ([grid](../investigations/contacts/k36.md), [figure](../investigations/contacts/figures/k36_context.pdf)).

| H3K36me2 level | H2AK119ub change | Δ total CG, points | Δ CAC, points |
|---|---|---:|---:|
| Top fifth | Top fifth | +2.34 | +3.27 |
| Top fifth | Bottom fifth | −0.91 | −1.30 |
| Bottom fifth | Top fifth | +0.07 | −0.02 |
| Bottom fifth | Bottom fifth | −0.62 | −0.58 |

The H2AK119ub contrast is +3.25 points of total CG where H3K36me2 is high and +0.69 where it's low. The deeper EM-seq libraries reproduce the CAC interaction at +4.02 points [3.73, 4.30], and +3.60 away from ATAC peaks.

Three more pieces fit.

- Inside single genes, with each gene's mean removed, bins gaining more H2AK119ub gain more total CG (residual r = .250).
- The lab's own EM-seq integration orders gene-body mCH by H2AK119ub status: median logFC −0.10 at gains, −0.18 unchanged, −0.23 at losses ([table](../../repos/emseq-repo/results/04_integration/k119ub_direction_wilcoxon.tsv)).
- 7,395 of 7,518 MeCP2-GST gain windows have more CAC methylation (mean +12.2 points). 1,099 of 1,194 loss windows have less ([non-CG study](../investigations/noncg/README.md)).

This is what a two-reader enzyme would do. DNMT3A's PWWP domain reads H3K36me2 and sets the broad neuronal mCA pattern ([Weinberg 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6742567/), [Hamagami 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10230755)). The DNMT3A1 N-terminus reads H2AK119ub ([Weinberg 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8283687), [Gu 2022](https://www.nature.com/articles/s41588-022-01063-6)). In reconstituted nucleosomes H2AK119ub promotes binding while H3K36me2 stimulates catalysis ([Wapenaar 2024](https://doi.org/10.1038/s44319-024-00306-3)).

I suspect Opus's megabase map and Astra's H3K36me2 grid are the same regions: gene-poor domains carrying long neuronal genes, which are also the mCA-rich, MeCP2-sensitive genes of [Gabel 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4480648). They haven't been overlaid.

Record 2 is late. The CAC-ranked MeCP2-GST contrast is +0.646 log2 in adults, +0.064 at P12 and −0.001 at P13. The H3K36me2-by-H2AK119ub term in total CG is +0.35 at P12 against +2.56 in adults. That fits a mark laid down over the postnatal DNMT3A window on top of a lesion that's already in place.

And because DNA methylation is measured on an absolute scale, record 2 says something CUT&RUN can't. The CAC losses (−1.30 points) where H2AK119ub share falls are real losses of DNMT3A product, far larger than the 0.1 to 0.2 point uncertainty in global conversion ([technical note](../investigations/noncg/technical.md)). So the redistribution has two real arms. Either H2AK119ub is truly lower there per nucleus, or DNMT3A1 is a limiting pool drawn toward the gaining regions. The second is your Ring1B logic applied one step downstream. I can't tell them apart from here.

What weakens this:

- After matching on compartment, H2AK119ub level, other marks, RNA and early DNA, the H3K36me2 interaction falls to +0.59 for total CG and to about 0 for CAC, on small effective samples. The regional signature is solid. A specific two-mark requirement is unproven.
- For total CG, H2AK119ub still adds after RNA, H3K27ac and ATAC changes are in the model (ΔQ² +0.035). For CAC that test is missing.
- At 2 to 5 kb the relationship reverses. The side with the larger H2AK119ub gain has less 5mCG (−0.27) and more 5hmCG (+0.44). It turns positive for 5mCG only at 12.5 to 50 kb (+0.79) ([asymmetry](../investigations/asymmetry/README.md)). Near elements, H2AK119ub gain shows where the activity is, and that's TET territory.

## Record 3: the 5hmC share follows transcription

The second axis belongs to TET. I think it explains most of the "coordinated 5mC gain and 5hmC loss" in Result 5 of the [methylation outline](../../repos/astra-sources/research/Methylation-Paper.md).

- The compartment association with 5hmC share is mostly shared with RNA. Adding the compartment change improves held-out prediction by 0.050 before RNA changes enter and 0.009 after.
- Two sets of long genes with the same H2AK119ub change (difference +0.002) differ by −0.264 log2 in RNA and −0.238 in H3K27ac. Their DNA differs by +1.69 points of 5mCG and −1.60 of 5hmCG. The sum differs by +0.09.
- Among genes with the P12 pattern, 125 of 244 in the top fifth of normal P20 acetylation reverse in adults. In the bottom fifth, 0 of 245 do. In the top fifth 5mCG is +1.26, 5hmCG −1.19, total +0.07 [−0.25, +0.40] ([gene histories](../investigations/progression/README.md), [figure](../investigations/progression/figures/acetylation_outcomes.pdf)).
- Of 5,559 gene bodies with higher 5mCG and lower 5hmCG, 3,627 have a total within 1 point of zero by estimate.
- The lab's integration table: gene-body CG 5mC change against mCH change, Spearman 0.11 over 20,891 genes. 9,503 genes have 5mC up with mCH down, and 2,714 have both up ([correlation](../../repos/emseq-repo/results/04_integration/cg_mch_correlation.tsv), [quadrants](../../repos/emseq-repo/results/04_integration/cg_mch_quadrant_counts.tsv)). If the 5mCG gain were new DNMT3A deposition, CH should rise with it. The overall sign of mCH depends on the λ correction, so I lean on the weak correlation more than on the counts.
- Tet1, Tet2 and Tet3 RNA are unchanged in adults (+0.13, +0.03, 0.00 log2). This isn't less enzyme.

A shift between 5mC and 5hmC at a fixed total is what less oxidation of existing 5mC looks like. In granule neurons 5hmCG accumulates in transcribed genes ([Mellén 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3653293), [Mellén 2017](https://doi.org/10.1073/pnas.1708044114)), so lower transcription from record 1 is a sufficient cause. The 5hmC share is a slow readout of how much a gene or domain has been transcribed.

The same reading covers regulatory elements.

- At sites that normally lose methylation as they activate, controls lose 30.5 points and mutants 22.3, a 27% shortfall. At sites that normally gain, the shortfall is 6% ([acquisition](../investigations/acquisition/README.md)).
- Of 3,043 normally demethylating windows with lower H3K27ac, 2,690 carry over 5 points more modified CG ([activation](../investigations/acquisition/activation.md)).
- At closing ATAC sites the center gains both 5mCG (+6.95) and 5hmCG (+5.15), while the flanks gain 5mCG and lose 5hmCG (−2.34). Astra showed this center-flank difference disappears once CpGs are matched on control level (+7.49 to +0.57), and that the 5hmC share drops in both windows (log2 odds −0.37 and −0.46) ([same-CpG study](../investigations/dyads/README.md)).

One statement covers center and flank: where an element weakens, total modification rises and the oxidized share falls.

The alternative for record 3 is cell mixture, because 5hmC and A/B state covary across brain cell types ([Bai et al.](https://link.springer.com/article/10.1186/s13059-026-04351-0)). Astra's adjustments for non-granule profiles leave the compartment and 5hmC differences in place, so I rank mixture second here.

A speculation, marked as one. BAP1 sits in a complex with HCF-1 and OGT ([Dey 2012](https://pubmed.ncbi.nlm.nih.gov/22878500/)), and TET2 and TET3 bind OGT and act through HCF-1 at active promoters ([Deplus 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3590984)). A direct BAP1-to-TET link is conceivable. The data don't need it, and I wouldn't spend on it before the cheaper explanations are tested.

## The fork: Polycomb captures CpG-rich elements before DNMT3A gets them

Astra's headline finding is that two groups of regions with the same normal trajectory (31% to 64% modified CG) end at 55% and 69% in mutants ([matched regions](../investigations/regulatory_dna/README.md), [figure](../verification/same_sites.pdf)). The split survives matching on raw H2AK119ub gain: both groups gain 0.754 log2 and the DNA effects are −7.46 and +7.36 points ([raw-count test](../investigations/masking/ubiquitin.md)).

I agree with the measurement. I read it as a fork in what happens to an element once it's been dampened, and I think the existing tables say more about the direction of the arrow than Astra claimed.

**The methylation sign follows local activity.** In the comparison matched on relative H2AK119ub change (+0.406 in both groups), accessibility differs: ATAC +0.345 log2 in the deficit group and −0.156 in the excess group ([geography](../investigations/regulatory_dna/geography.md)). Genome-wide, with no developmental selection, the same two chromatin classes differ by about −6.4 points. In stable regions it's about −3, and in normally demethylating regions −15 to −19 ([replication](../investigations/regulatory_dna/replication.md)). More open with more H3K4me3 goes with less methylation, and less acetylated goes with more, whatever the trajectory. That's long-known behavior of regulatory DNA: occupancy and H3K4 methylation keep DNMT3A out ([Ooi 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2650820)).

**The deficit group is a particular kind of element.** The sharpest subset is 143 to 145 RING1B-gain summits in regions that are low-methylated at P12 only. Controls gain 27.1 points there and mutants 12.8 ([developmental test](../investigations/valleys/README.md), [figure](../investigations/valleys/figures/acquisition.pdf)).

- 91 of 100 distal ones are atlas elements whose accessibility peaks in differentiating granule cells and falls with maturation (7.3, then 3.9, then 1.9).
- The acquisition deficit is larger in CpG-rich windows ([acquisition](../investigations/acquisition/README.md)).
- In mutants, H3K4me3 (+1.20 log2) and ATAC (+0.69) rise at the center, while RING1B (+1.47) and H3K27me3 (+0.44) rise across center and flanks alike ([raw fragments](../investigations/valleys/chromatin.md)).

A broad Polycomb gain around a focal open, H3K4me3-positive, unmethylated core is what a bivalent-type Polycomb target looks like.

**Chromatin differs before DNA does.** Astra lists "which feature changes first" as an open test. The tables already hold part of the answer. At these same sites the P12 mutants have more H3K27me3 (+0.31 log2) and less H3K27ac (−0.31), while the P12 DNA difference is +0.60 points [−0.02, +1.22]. The 13.7-point deficit appears afterward. The ages are different animals, so this is order at the cohort level. It favors Polycomb first.

**The mechanism has precedent.** PRC1.1 reaches unmethylated CpG-rich DNA through KDM2B ([Farcas 2012](https://elifesciences.org/articles/00205)), and without KDM2B, Polycomb-bound CpG islands become densely methylated ([Boulard 2015](https://www.nature.com/articles/ng.3272)). So Polycomb-bound CpG-rich DNA is actively protected. PRC2 settles on CpG islands by default once transcription stops ([Riising 2014](https://www.pubmed.gov/24999238/)). DNMT3A1 is found at the shores of bivalent CpG islands while their cores stay unmethylated ([Manzo 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5709737)). And these exact sites need DNMT3A1 in cortex: they lose 24 points without it and 10 without its N-terminal region. The enzyme is required here and blocked here.

My hypothesis, then. In normal maturation an early element loses its factors, BAP1 keeps H2AK119ub from persisting on it, and DNMT3A methylates it. In the mutant, H2AK119ub has already accumulated while the element was active. When the factors leave, PRC1 and PRC2 feed back on that H2AK119ub and on the unmethylated CpGs, the site becomes a small Polycomb domain, and methylation is kept out. More H2AK119ub gives less methylation here, the opposite sign from record 2.

**The same logic may answer the manuscript's open question** about why only some H2AK119ub-gaining loci acquire H3K27me3.

- Low-level gain is the rule. 1,897 of 4,752 active H2AK119ub-gain sites have a supported H3K27me3 increase. Only 54 become peaks, and 1,685 stay below the bottom decile of real peaks ([H3K27me3 reads](../investigations/polycomb/adult.md)).
- Opus showed the gain tracks H3K27ac loss about as much as H2AK119ub gain ([matching](opus_audit/me3_matching/README.md)).
- New peaks concentrate where H3K27me3 was already rising at P12 and H3K36me2 did not rise: 41 of 54 in 694 sites ([Polycomb study](../investigations/polycomb/README.md)).

H3K36me2 both inhibits PRC2 and recruits DNMT3A. So a dampened region seems to be claimed by one of two repressive systems that exclude each other: DNMT3A where H3K36me2 is high (record 2), Polycomb where it's low and CpGs are dense (the fork). I haven't found H3K36me2 level and CpG density compared between Astra's two groups before matching. That comparison tests this directly.

Caveats. The reverse arrow is possible, since unmethylated CpGs recruit Polycomb. The P12 ordering argues against it and can't exclude it. H3K4me3 has no P12 mutant data. RING1B CUT&RUN signal may partly follow accessibility, although its breadth argues against that. And granule cells stuck in a differentiating state would produce the same site list.

## What happens in Polycomb domains

Opus is right that CUT&RUN shares can't say whether H3K27me3 domains lose H2AK119ub per nucleus. Two other data types can speak to it.

Hi-C contact preference doesn't depend on CUT&RUN scaling. Contacts among RING1B-bound hubs across chromosomes are weaker in mutants at P13 (median −0.20 log2, 78% of edges negative, edges chosen in other animals) and in adults (about −0.34 to −0.40 after correcting edge selection) ([Hi-C audit](opus_audit/hic_outside_note/README.md), [summary](opus_audit/SUMMARY.md)). Something about Polycomb clustering is weaker, early, in different animals from the CUT&RUN.

The CAC losses in record 2 are the second line.

Against a large effect: Hox H2AK119ub share falls on every date (−0.63), yet Hox H3K27me3 is unchanged and Hox genes stay silent. And H3K27ac rises nearly as much in unmarked chromatin as in H3K27me3 peaks (+0.19 against +0.28).

My reading: Polycomb domains are probably somewhat depleted or loosened, the functional cost is small, and "heterochromatin becomes euchromatinized" claims more than the data hold.

## Things that make more sense together

Some are stated above. I collect them because they're the connections I think the earlier work missed.

1. **Opus's megabase map and Astra's H3K36me2 grid** probably describe one territory in two assays. Overlaying the 1 Mb H2AK119ub map with CAC, MeCP2-GST and H3K36me2 is an afternoon of work.
2. **Sign flips with age are mostly one rule on two baselines.** Shown for H3K27ac. Likely for 5hmC too. Among genes with the same early response, low-activity genes keep "less 5mC, more 5hmC" at both ages while high-activity genes reverse, and control 5hmC level predicts which. From the progression table, the mutant 5hmC spread between those activity classes is 80% of control in adults and 93% at P12 (my arithmetic).
3. **The DNA difference between Astra's two groups follows accessibility,** in a comparison designed to equalize H2AK119ub.
4. **The lab's CG-versus-CH table** already separates records 2 and 3.
5. **Timing at the fork** is partly answered by P12 chromatin and DNA at the same sites.
6. **The strand result belongs with record 3.** In both of Astra's groups 5hmCG is lower, and in both the strand gap shrinks. In controls most of the gap that grows with age is a 5hmCG gap (slope 0.38 to 2.47 per SD, against 0.80 to 1.65 for 5mCG) ([strand study](../investigations/evoc_strands/README.md)). 5hmC is known to be strand-asymmetric with its own sequence bias ([Yu 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3589129)). A proportional model explains the overall change (residual −0.16 [−0.38, +0.06]) and single-CpG agreement between assays is r = .07 ([timing tests](../investigations/evoc_strands/timing.md)). I'd file it under record 3 and stop there. One loose thread: Dnmt1 RNA is up about 25% at both ages (q = .004), and the unfavored strand gains 5mCG (+0.82) while losing 5hmCG (−0.76). More maintenance-type completion of half-modified CpGs would do that. Speculation.
7. **About a fifth of the genomes in every mutant library are unrecombined.** Floxed-exon retention is 0.19 to 0.27 across evoC, EM-seq and Hi-C ([genotype sweep](opus_audit/genotype_sweep_dna_hic_rna/README.md)). Bulk effects understate per-cell effects by about that much. With this Atoh1-Cre line, another floxed gene was not excised in lobules IX, X and part of VIII ([Pan 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC3023111)). If that holds for Bap1, each mutant cerebellum contains wild-type granule cells in a known place. That would be a free internal control.
8. **Loops are late, hubs are early.** Hub and compartment effects are present at P13. Differential loops are mostly adult (165 against 2,910 stringent calls, and the P13 libraries are deeper). Loops may belong with the slow records. CTCF binding is methylation-sensitive at some motifs, so loop anchors gaining CG methylation are worth a look. Low priority.

## Is the question wrong?

Partly. "Does H2AK119ub recruit DNMT3A?" is a fair question asked at the scale and with the readout least able to answer it (CG 5mC inside peaks).

The question the data answer best: once an element or a gene has been turned down, what decides whether the neuron methylates it, stops oxidizing it, or hands it to Polycomb? Bap1 loss is the perturbation that lets you ask. The DNMT3A question becomes one branch of it.

## What I'd reconsider

**"BAP1 maintains the distinction between euchromatin and heterochromatin."** The euchromatic half holds on every scale. The heterochromatic half depends on the normalization, and Figure 1L holds only on the percentile scale. I'd retitle around what's solid: BAP1 keeps H2AK119ub off active chromatin in proportion to its activity.

**The limiting Ring1B pool.** After Opus's audit, RING1B loss at Hox has no support, and the RING1B gain at H2AK119ub-gained sites is the solid part. Keep the pool as a hypothesis. Hi-C hub contacts and CAC losses are better evidence for it than the RING1B heatmaps.

**H2AK119ub as a local guide for DNMT3A at enhancers and CpG island shores.** At that scale the data go the other way. I'd restate the hypothesis as regional and conditional on H3K36me2, with non-CG methylation as its primary readout.

**"Increase in H2AK119ub leads to a global 5mC increase and 5hmC decrease at gene bodies."** Two processes. The total follows H2AK119ub. The balance between 5mC and 5hmC follows transcription. Report sum and share, never 5mC alone.

**Reduced Tet expression.** Unsupported. Drop it.

**MeCP2-GST as a reader of chromatin state.** Here it reads non-CG methylation. It's your best assay for record 2 and should be presented that way, with EpiCypher's caveat that non-CG detection isn't validated for the reagent.

**"Progressive perturbation."** The transcriptome and histone lesion are largely in place at P12. What progresses is the methylation record. That's a sharper claim than "more genes change with age", and it's better supported.

**Astra's two-group headline.** Correct and carefully done. But the groups are defined by mutant chromatin responses, cover a minority of sites (about 3,100 and 7,000 of 83,834), and after broader adjustment both effects are negative (−5.15 and −0.41). I'd present it as the fork with its P12 ordering. That gives it a direction and a mechanism to test.

**Developmental delay.** I agree with Astra that a single delay axis fails. A subpopulation stuck at an intermediate stage is a different hypothesis, and it's still alive for the fork.

## The competing explanations

**A. A mixture of cell states.** Some mutant granule cells could sit in an abnormal or immature state while the rest are normal. That would compress contrasts and keep early elements open and unmethylated.

Against it: CAC methylation rises by 12 points at thousands of sites, and immature cells carry less mCA. Granule weight estimated from methylation markers away from regulatory elements is unchanged (−0.18 points) ([composition](../investigations/composition/README.md)). Adult granule RNA signatures are stable (top-100 score −0.04) ([RNA markers](../investigations/rna/COMPOSITION.md)). The 69-versus-1,769 ATAC test goes the wrong way for any earlier state.

Still open: the fork. The mixture bound is exceeded only under some matching choices ([mixture assessment](integrated/assessment.md)).

**B. Trans effects through transcription factors.** 4 Zic genes fall in adults, and Zic binding separates early from late elements ([Frank 2015](https://doi.org/10.1038/nn.3995)). A changed factor network could reshape enhancers with no local role for H2AK119ub.

Against it as the origin: at P12 the canonical elements show a third to half of the adult change while Zic RNA is unchanged in the early cohort, and the acetylation contrast is present at sites without Zic. As an amplifier later on, it's likely.

**C. BAP1 as scaffold.** Loss of the complex (HCF-1, OGT, FOXK, ASXL, MLL3) could lower enhancer activity whatever happens to H2AK119ub. In cell lines, removing PRC1 is reported to rescue much of the transcriptional defect ([Campagne 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6341105)). In neurons it's untested. Only a catalytic-dead allele or a PRC1 manipulation can tell.

**D. Activity alone drives DNMT3A.** Record 2 could follow from record 1 through transcription-dependent exclusion of DNMT3A, with H2AK119ub a bystander. This is the hardest one to separate from your model with current analyses, and the most useful to test.

**E. Technical.** Lower H3K27ac enrichment in mutant libraries (−0.10 to −0.14 log2) can mimic compression and absorbs about a third of the late/early effect when used as a covariate. The DNA assays aren't exposed to this, which is one reason I lean on them.

## Which agreements count as independent

- evoC and deep EM-seq use the same 24 adult mice in 4 pools per genotype. Their agreement checks the chemistry. It adds no animals.
- Total CG and CAC are different cytosines read from that same DNA. Their shared tie to H2AK119ub has separate measurement error and shared biology.
- The 4 pilot mice sit inside those pools. The 12 H3K36 mice are evoC batch 2.
- CUT&RUN, RNA, Hi-C and DNA come from different animals. Agreement across coordinates isn't inflated by per-animal noise.
- MeCP2-GST and CAC are different animals and different assay types. This is the best cross-check in record 2.
- 5mC and 5hmC from one library are mutually exclusive calls, so sampling couples their changes negatively. Astra's corrected products handle this. Older correlations between them don't.
- CUT&RUN signals are shares. A gain somewhere is a loss elsewhere.
- P12 and adult differ in cohort, batch and processing. Every age comparison carries that.
- External datasets supply normal references only.

## Questions whose answers would change my mind

### For Astra, with existing data

**1. Does DNMT3A product follow H2AK119ub or activity when the two come apart?** Opus's held-out classes give a ready-made 2 by 2: elements with H2AK119ub up and H3K27ac flat (about 960), H3K27ac down and H2AK119ub flat (about 600), both (about 3,650), neither (about 1,050). Measure total modified CG, CAC methylation from the deep EM-seq libraries, and 5hmC share. Do it at the center, at 1 to 2 kb where the H2AK119ub gain peaks, and across the surrounding 25 kb, in adults and at P12.

| Class | If H2AK119ub recruits DNMT3A1 | If DNMT3A follows activity |
|---|---|---|
| H2AK119ub up, H3K27ac flat | CAC and total up, strongest at 1 to 2 kb | no change |
| H3K27ac down, H2AK119ub flat | no change in CAC | CAC and total up |
| 5hmC share, any class | follows H3K27ac | follows H3K27ac |

Record the predictions before looking. This is my highest priority.

**2. What decides the fork?** Using control-only features (CpG observed/expected, control H3K36me2, control H3K4me3 and H3K4me1, the normal P12-to-adult trajectory, atlas stage), predict which dampened sites gain methylation, which fail to acquire it, and which gain an H3K27me3 peak. If CpG density and low H3K36me2 carry the prediction, the two-systems idea stands. If no control feature predicts it, look harder at mixture. Then measure CAC in the two matched groups. Polycomb capture predicts CAC is also low in the deficit group.

**3. Is it one territory?** Correlate Opus's 1 Mb H2AK119ub map with the changes in CAC, MeCP2-GST and total CG, and with control H3K36me2. Then ask whether megabases losing H2AK119ub share lose CAC in absolute points. Yes means the redistribution has a real losing arm.

**4. Is record 1 one curve?** For H3K27ac, ATAC and 5hmC share, plot the genotype effect against the control level of the same site at the same age, with disjoint controls. One curve at both ages supports proportional dampening. Then check whether the exceptions are sites with non-granule contributions. The history analysis hints at this (+0.39 log2 accessibility in other cell classes).

**5. Do single molecules look mixed?** At fork sites and late enhancers, use reads spanning 3 or more CpGs. A mixture of normal and arrested cells predicts the same all-methylated and all-unmethylated read classes in new proportions. A change inside every cell predicts more intermediate reads. evoC and EM-seq reads can both do this.

**6. Do records 2 and 3 separate in the same bins?** Correlate the CAC change with the total CG change and with the 5hmC share change, at 25 kb and in gene bodies. I expect a clear positive correlation with the total and little with the share.

I'd put the strand model that tops [Astra's own next-session list](../memory/handoffs/next_session.md) below all 6. Its likely answer (mostly proportional) is already visible, and it doesn't discriminate between the explanations above.

### New experiments

**1. Single-nucleus RNA plus ATAC on adult and P12 mutant cerebellum.** It separates mixture from within-cell change. Unrecombined granule cells in the same animal become internal controls if the lobule mosaicism holds. A BAP1 immunostain across lobules would tell you quickly whether it does.

**2. One intermediate age, P21 to P28, same preparation,** for EM-seq, evoC and the main CUT&RUN marks. Records 2 and 3 and the fork should all emerge in this window, after record 1.

**3. Delete Bap1 after the DNMT3A window,** with a late granule-cell Cre or AAV-Cre in adults. The lesion and record 1 should still appear, since they're ongoing. Record 2 and the fork should be much weaker if they need the developmental window. This tells you whether the adult methylome is a scar or a steady state, which matters for any thought of reversal in patients.

**4. The planned Bap1-by-Dnmt3a crosses, with the right readouts.** For a DNMT3A1 allele lacking the N-terminal reader, the lab model predicts loss of the extra CAC and MeCP2-GST gain in H3K36me2-high regions, with record 1, record 3 and the fork's chromatin intact. An activity-follower model predicts little change in the Bap1 effect. Astra's caution applies: Dnmt3a loss alone drops these sites about 30 points ([cerebellar Dnmt3a](../investigations/cerebellar_dnmt/README.md)), so check the measurable range first.

**5. Separate catalysis from scaffold** with a catalytic-dead knock-in or a KIS variant (your Aim 3), or by lowering PRC1 activity in the Bap1 mutant. If H2AK119ub is the cause, record 1 should need the catalytic defect and should soften when PRC1 is reduced.

**6. A calibrated per-nucleus H2AK119ub measurement** (Opus's proposal). It decides the heterochromatin question and little else. I rank it below the others for the biology and above them for the histone paper.

**7. At the fork: KDM2B, a PRC2 subunit and H3K4me3 at P12 and P21,** with an IgG per genotype. Polycomb-first predicts occupancy rises before the methylation deficit.

## If I were advising the program

Lead the histone paper with the activity-graded lesion and proportional dampening. It's the cleanest result you have, it's new in neurons, and it doesn't depend on the normalization fight.

Rebuild the methylation paper around non-CG methylation and MeCP2-GST as the readout of DNMT3A, with sum and share reported separately for CG. Make the central claim regional and conditional on H3K36me2. Show the fork as the informative exception.

Spend the next compute on question 1, then 2 and 3. Spend the next wet-lab money on single-nucleus multiome and the P21 to P28 time point before the double mutants, because both change how you'd read the double mutants.

Keep the forebrain physiology separate, as you already do. The long-gene and MeCP2 connection is a tempting bridge to seizures (MeCP2 loss raises BRD4 activity at its targets, [Xiang 2020](https://pubmed.ncbi.nlm.nih.gov/32526163/)), but no experiment here tests it in forebrain.

## Limits of this review

I recomputed nothing. Every claim inherits the limits of the analysis behind it: bulk tissue, 4 DNA pools per group, different animals across assays and ages, 1 allele and 1 Cre line, and a large exploratory search with no global error control.

The three-record structure is my inference from correlations across genomic positions. The "about 0.75" table lines up numbers computed on different regions with different estimators. The fork mechanism, the DNMT3A1 pool idea, the Dnmt1 thread, the BAP1-OGT-TET link and the lobule mosaic are hypotheses. I've marked the speculative ones where they appear.

Cross-assay agreement here is agreement across genomic coordinates. It's protected from per-animal noise because the animals differ. It's exposed to anything shared by the colony, the allele and the Cre-linked chr8 haplotype.

## Literature beyond the project's collection

Sources I checked for this review, in addition to the project's [literature index](../literature/README.md).

- [Fursova et al. 2021, Genes Dev](https://pmc.ncbi.nlm.nih.gov/articles/PMC8091973/). BAP1 constrains pervasive H2AK119ub1 in ESCs; loss lowers transcription.
- [Conway et al. 2021, Mol Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC8428331/). Diffuse H2AK119ub in BAP1-null ESCs titrates Polycomb from its targets.
- [PR-DUB in oocytes, 2025 bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2025.07.24.666633.full.pdf). BAP1 protects broad H3K27ac in gene-poor regions from ectopic H3K27me3. Not peer reviewed when I read it.
- [Campagne et al. 2019, Nat Commun](https://pmc.ncbi.nlm.nih.gov/articles/PMC6341105) and [Kolovos et al. 2020, Genome Res](https://genome.cshlp.org/content/30/8/1119). PR-DUB promotes transcription by opposing PRC1.
- [Wang et al. 2018, Nat Med](https://pmc.ncbi.nlm.nih.gov/articles/PMC6055231). BAP1 and MLL3 at enhancers.
- [Weinberg et al. 2019, Nature](https://pmc.ncbi.nlm.nih.gov/articles/PMC6742567/). H3K36me2 recruits DNMT3A to intergenic regions.
- [Weinberg et al. 2021, Nat Genet](https://pmc.ncbi.nlm.nih.gov/articles/PMC8283687). PWWP-mutant DNMT3A relocates to H2AK119ub-marked CpG islands.
- [Gu et al. 2022, Nat Genet](https://www.nature.com/articles/s41588-022-01063-6). The DNMT3A1 N-terminus binds H2AK119ub and is needed postnatally.
- [Manzo et al. 2017, EMBO J](https://pmc.ncbi.nlm.nih.gov/articles/PMC5709737). DNMT3A1 at the shores of bivalent CpG islands.
- [Hamagami et al. 2023, Mol Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC10230755). NSD1 and H3K36me2 pattern neuronal non-CG methylation.
- [Stroud et al. 2017, Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC5693680). Early-life transcription suppresses DNMT3A binding and mCA deposition.
- [Gabel et al. 2015, Nature](https://pmc.ncbi.nlm.nih.gov/articles/PMC4480648). MeCP2 and mCA repress long genes.
- [Xiang et al. 2020, Mol Cell](https://pubmed.ncbi.nlm.nih.gov/32526163/). BRD4 dysregulation in MeCP2-mutant neurons.
- [Boulard et al. 2015, Nat Genet](https://www.nature.com/articles/ng.3272). KDM2B (FBXL10) protects Polycomb-bound CpG islands from de novo methylation.
- [Farcas et al. 2012, eLife](https://elifesciences.org/articles/00205). KDM2B brings PRC1 to unmethylated CpG islands.
- [Riising et al. 2014, Mol Cell](https://www.pubmed.gov/24999238/). Silencing triggers PRC2 recruitment to CpG islands.
- [Ooi et al. 2007, Nature](https://pmc.ncbi.nlm.nih.gov/articles/PMC2650820). Unmethylated H3K4 is required for de novo methylation.
- [Mellén et al. 2012, Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC3653293). 5hmC in active neuronal genes and MeCP2 binding.
- [Yu et al. 2012, Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC3589129). Base-resolution 5hmC shows strand asymmetry and sequence bias.
- [Dey et al. 2012, Science](https://pubmed.ncbi.nlm.nih.gov/22878500/) and [Deplus et al. 2013, EMBO J](https://pmc.ncbi.nlm.nih.gov/articles/PMC3590984). BAP1 with HCF-1 and OGT; TET2/3 with OGT and HCF-1.
- [Pan et al. 2009, Cell Tissue Res](https://pmc.ncbi.nlm.nih.gov/articles/PMC3023111). Tg(Atoh1-cre) fails to recombine in posterior cerebellar lobules.
- [Field et al. 2019, Clin Cancer Res](https://pmc.ncbi.nlm.nih.gov/articles/PMC6744995). BAP1 loss repatterns DNA methylation in uveal melanoma. Background only.

For most of these I read abstracts and summaries, not full text. Check the primary paper before building an argument on any one of them.
