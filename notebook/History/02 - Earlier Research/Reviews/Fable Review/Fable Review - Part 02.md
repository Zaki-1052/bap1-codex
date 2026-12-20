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
