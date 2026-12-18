<!-- reviews/ring_dna/response.md -->

## Bottom line

The strongest claim the data actually license is narrow: among H2AK119ub-gain summits in adult *Bap1* mutants, those overlapping a control H3K27ac peak show a relative *increase* in **total modified CG**, whereas non-active summits and RING1B-gain summits do not (or decrease). That contrast is internally reproducible (two batches, directionality, reciprocal framing). But as presented it does **not** discriminate your lab's model (H2AK119ub gain → preferential DNMT3A1 deposition) from the generic alternative you are worried about — enhancer decommissioning in which H3K27ac loss, PRC1/RING1B occupancy, and DNA-modification gain simply co-occur. Three features make the DNMT3A1 interpretation currently unsupported *over* the generic one:

1. "Total modified CG" conflates 5mC and 5hmC, and the active subset is exactly where that conflation matters most.
2. The "active" set is a post-hoc, low-baseline, high-ub-gain, low-H3K27me3 selection — the regime where regression to the mean and cause/consequence ambiguity are maximal.
3. DNMT3A and TET occupancy are unmeasured, so "deposition" is inferred, not shown.

So the honest answer to "what does this add to a generic convergence of regulatory states?" is: **little that is specific yet**, but you hold the data to change that — chiefly the 5mC/5hmC split and the external Dnmt3a-loss methylomes.

## Largest threats, each with a falsifying quantitative test

**1. 5mC/5hmC conflation (most important).** You state the chemistry classifies methylated vs hydroxymethylated calls but you report the sum. In granule neurons 5hmC is abundant and is concentrated at active enhancers/gene bodies — i.e., precisely your "active" set. A +7.67 pt "modified CG" gain at H3K27ac sites is fully consistent with increased **5hmC (TET/oxidation)**, which would *contradict* a DNMT3A1 de-novo-deposition story.
- *Falsifier:* split the +7.67 (and the −4.69 at "other") into 5mC and 5hmC components per library. DNMT3A1 model predicts the active-site gain is carried by 5mC; if ≥ half the gain is 5hmC, or if 5mC is flat/down while 5hmC rises, the deposition account is falsified in favor of an oxidation/activity account. Do the same split on the −2.14 at RING1B-gain sites.

**2. Selection on the outcome + regression to the mean.** The active set was chosen after inspecting multiple marks and the *Eomes* case, and it starts strongly hypomethylated (median gap −19.40; P(active>other)=33.7% in control). Selecting the lowest-baseline sites guarantees apparent "gain" toward the mean under any noise. Note also that even in mutant P(active>other)=46.6% < 50%: active sites don't become hyper-modified, the gap just *closes* — the signal is mean-reversion-shaped.
- *Falsifier:* repeat the active-vs-other contrast after matching the two groups on baseline modification (and on baseline H2AK119ub). Independently, estimate the floor by running the identical pipeline on a **control-split-half** (batch1 control vs batch2 control, or male vs female control pools): if a comparable gap-closing appears with no genotype difference, the effect is largely RTM/technical.

**3. Cause vs. consequence (the generic-convergence threat you named).** The control-acetylated group *loses* H3K27ac on average — these are enhancers being switched off. Methylation gain at decommissioned enhancers is a standard consequence of silencing, not evidence that ub recruits DNMT3A1. This is the alternative you most need to exclude.
- *Falsifier:* use RNA. Regress the per-locus DNA change on (a) H3K27ac loss / nearest-gene expression change and (b) H2AK119ub gain magnitude jointly. If expression/H3K27ac change explains the DNA gain and H2AK119ub adds nothing, the pattern is decommissioning, not ub-directed deposition.

**4. The "active" label is a proxy for bigger ub gain and lower polycomb.** You report the active subset has substantially stronger H2AK119ub gain and much lower baseline H3K27me3. So "activity context" may just be selecting large-ub-gain / non-polycomb sites.
- *Falsifier:* fit DNA change ~ H2AK119ub-gain magnitude (continuous) + baseline H3K27me3, then add the H3K27ac label. Partial it out: if the +7.83 interaction collapses once ub-gain magnitude and baseline H3K27me3 are in the model, the "activity specificity" is spurious.

**5. Pseudoreplication / illusory precision.** The site-level CI [6.94, 8.71] treats ~hundreds–thousands of genomically clustered summits as independent; true n is 4 pools × 3 animals per age/genotype. That the chromosome-omission CI widens to [4.21, 11.44] is the tell — spatial clustering carries much of the "precision." Developmental (P12→adult, +7.34) and the "modified" comparisons are additionally confounded because ages are separate cohorts/processing and age varies within the adult label.
- *Falsifier:* report the chromosome-jackknife (or animal-pool-level) interval as the primary uncertainty, and give a pool-level mixed model with site as random effect. If the effect is not significant at the pool level, precision was pseudoreplicated. For the P12→adult claim, show it survives within-batch contrasts; otherwise treat it as cohort/batch.

**6. Non-independent "validation."** The reciprocal RING1B-centered analysis and the raw-fragment recount reuse the same cohorts and events, as you note; the one extra RING1B pair is a small subset. These are robustness checks, not independent replication, and shouldn't be weighted as confirmation.

**7. Cross-chemistry / mask mismatch for the RING1B arm.** The 484-site −2.14 comes from a 3v3 crosslinked RING1B DiffBind on a different reference mask than the 6v6 H2AK119ub. You show masking barely moves it (−2.14→−2.16), which is reassuring, but the remap is still outstanding and the n is small.

## Highest-value tests you can run on existing data (ranked)

1. **Split 5mC vs 5hmC** at the active/other and RING1B-gain/loss sets (above). Single most decisive test; it either saves or sinks the DNMT3A1 interpretation.
2. **External sorted-neuron Dnmt3a-isoform-loss cortex methylomes.** Overlap your active-gain loci with loci that lose methylation upon DNMT3A1 (long-isoform) loss. The deposition model predicts your gain sites are DNMT3A1-dependent (lose/fail-to-gain in the isoform-null). If they are *not* DNMT3A1 targets, the mechanism is unsupported. Caveat the cross-tissue (cortex) and cross-context limits explicitly; use it as directional, not definitive.
3. **H3K36me2 (and H2A.Z).** DNMT3A1 targeting in neurons is tightly coupled to H3K36me2, a competing recruitment route that co-localizes with active chromatin. Test whether the active-gain loci track H3K36me2 rather than H2AK119ub. If the DNA gain follows H3K36me2 density, "activity context" is a DNMT3A substrate-chromatin effect independent of ub.
4. **RNA, locus-paired.** Does H3K27ac loss at active sites correspond to transcriptional downregulation, and does DNA gain track expression change after conditioning on ub? Separates decommissioning from ub-directed deposition.
5. **Baseline-matched and control-split-half re-analysis** to quantify the RTM/floor contribution.
6. **Continuous decomposition** of the interaction against ub-gain magnitude and baseline H3K27me3 (threat 4).
7. **snmC adult brain** as an orthogonal check that the *total*-modified gain at these loci is not a chemistry artifact — limited, since it also cannot split 5mC/5hmC, so use only for corroboration, not mechanism.

## Observations the averaging hides

- **Direction asymmetry.** 4/100 active vs 118/384 other show large *decreases*. The contrast is as much "non-active ub-gain sites lose modification" (consistent with your intro's "decreases in part of repressed chromatin," and with 5hmC loss or demethylation) as "active sites gain." Report the full per-site distribution (not just means) for each group and both batches; a bimodal "other" group would reframe the finding.
- **Gap-closing ≠ hypermethylation.** Framing the result as the active/other gap narrowing (−19.40→+0.38; 33.7%→46.6%) is more faithful than "active sites gain methylation." Keep that framing.
- **RING1B-gain sites run opposite to bulk** (−2.14 vs +3.09). Rather than averaging these away, this heterogeneity is the actual signal and argues against a single "ub→more methylation" rule; treat the RING1B-gain and active-enhancer populations as distinct processes.
- **Low baseline H3K27me3 in the active set** sits awkwardly with a polycomb/ub-centered mechanism and deserves foregrounding, not a footnote.

Net: keep the activity-context observation — it's real and reproducible — but, until the 5mC/5hmC split and a Dnmt3a-dependence test are in, present it as *association compatible with decommissioning and oxidation*, not as evidence for preferential DNMT3A1 deposition, and report pool-level/chromosome-jackknife uncertainty as primary.
