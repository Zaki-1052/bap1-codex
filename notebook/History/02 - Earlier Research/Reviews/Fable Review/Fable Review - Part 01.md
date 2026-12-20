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

