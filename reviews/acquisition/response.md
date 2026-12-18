<!-- reviews/acquisition/response.md -->

# Scientific review — for primary Astra

Working only from your text. I'll separate the strength of the aggregate observation from the mechanism, flag where selection/mixture/chemistry could be generating the striking effects, and end with a short list of decisive, data-only tests.

## What is actually new vs. what is inherited

Three things are genuinely new here:

1. **The loss-set interaction survives endpoint matching.** The headline is not "mutant loses less methylation at normally-losing tiles" (that alone is confounded by where the groups end up), but that after you predict and match on adult total, 5hmCG, and P12 total, the held-out WT adult levels differ by only −0.17/+0.37 between loss and gain sets while the *genotype* effect still differs by +6.48 (replicated at +6.40, coarser variants +6.35–7.3). That decoupling of endpoint from interaction is the most defensible result in the document, because it directly answers the most obvious confound.

2. **The ~144 intergenic late/bivalent elements** that normally gain methylation, fail to in mutant (+27.1 vs +12.8), and simultaneously gain RING1B, H3K27me3, H3K4me3 and ATAC. If real, co-acquisition of Polycomb *and* active marks with a DNA-methylation deficit at non-genic elements is the novel focal phenomenon.

What is **not** new, and is being over-read:

- **The generic acquisition program.** Dnmt3a cKO/Dnmt3a1-KO produce large negative modified-CG effects at the same loci including the RING1B group, and you state the external response "poorly discriminates which set is Bap1-sensitive." That means the gaining program itself is a standard DNMT3A-dependent late-enhancer de novo methylation program. Bap1-specificity is an added claim, not something the acquisition signal demonstrates.
- **The TET/5hmCG story.** Tet1 only mildly up, the Tet-TKO Purkinje sites transfer poorly, and the external KO "poorly discriminates." I would not build mechanism on TET.

## The single biggest threat: evolving cell mixture

You flag it yourself, and I think it is the dominant alternative explanation, not a secondary caveat. P12 and adult are different animals in different batches, so the "trajectory" is cross-sectional; batch is nested in stage and cannot be removed by any sex-balanced swap. Granule-lineage composition shifts continuously, and Bap1 loss plausibly shifts the proportion of differentiating vs. mature granule cells.

Crucially, your own numbers point this way. The 144 elements have accessibility 7.3 CPM at P14 *differentiating* granule, 3.9 at P14 *mature*, 1.86 at P63 — i.e. these elements are **open in the immature/differentiating state and close with maturation**, and normal development methylates them as they decommission. A mutant tissue enriched for the immature/differentiating fraction would show exactly: less methylation gain (deficit), retained ATAC, retained/"gained" H3K4me3, relative to a more-mature control. The "focal H3K4me3 gain" and "ATAC gain" in mutant could be **retention of the immature open state**, not de novo activation. The same logic explains the loss-set shortfall (less demethylation because fewer cells have progressed) and the H3K27ac association.

"Little evidence of a single global transcriptional delay" does **not** rule this out — you don't need a uniform delay, only a shift in the mixing proportions of a few granule maturation states, which is the expected phenotype of a neurodevelopmental Cre-cKO. So the aggregate observation can be strong *and* the proposed cell-intrinsic Polycomb mechanism still wrong.

The genotype-blind split protects you against selecting on the interaction, but not against mixture: it guarantees the *estimate* of the WT→mutant difference is unbiased *for whatever the bulk measures*, and the bulk measures composition × per-cell methylation jointly.

## Selection and scale concerns

- **Asymmetry is the informative part.** Gain interaction −1.85 (23/256 in permutation, ~p=0.09, effectively null) vs. loss interaction +8.19 (9/256, ~p=0.035). Pure regression-to-the-mean or symmetric mutant noise would blunt both sets selected at |20|; it doesn't. So the asymmetry is not a trivial selection artifact. But the direction of the asymmetry — mutant resists *demethylation* more than it resists *de novo methylation* — is equally consistent with "mutant cells are developmentally earlier" as with any Bap1-specific demethylation defect.
- **The ≥20-point threshold was set after seeing the RING1B subset.** Because selection is on *control* change and evaluation is held-out, the interaction estimate is protected; the real risk is that this threshold selects the regime where mixture leverage is largest (biggest dynamic range → biggest composition sensitivity). Report the interaction as a function of threshold (10/15/20/25/30) — if it grows monotonically with the selection cut, that is a mixture signature.
- **Biological n.** You correctly note a genomic interval is not a replicate and the chromosomal jackknife is not animal-level. The only biologically honest uncertainty is the 256-swap exchangeability permutation, and with extensive prior exploration those empirical p's (0.035 loss, 0.012 5hmCG-residual, 0.09 gain) are suggestive, not confirmatory. State the effective design clearly: 2 pools/condition in each held-out half, pools of 3. Don't let the jackknife interval do rhetorical work it can't support.

## Endpoint-chemistry concerns (DUET evoC)

- **Total modified CG is robust; the 5mC/5hmC split is not.** The total-CG interaction (+7.78–8.60 jackknife, +7.37–8.71 across comparisons) does not depend on the split. Lean on total. The specifically interesting claims — the +4.77 5hmCG residual beyond a 27% scaling, and the +3.11 5hmCG in the matched estimate — depend entirely on the chemistry that resolves 5mC from 5hmC, which is the fragile part of any oxidative/enzymatic method, especially at 5hmCG's low abundance.
- **Shared cytosine denominator couples the three channels.** Any genotype- or stage-correlated coverage difference propagates identically into 5mCG, 5hmCG and total; the "residual" is not independent of the 5mCG move. The "few tenths of a percent unresolved-type" calls are small on average but can concentrate.
- Before interpreting the 5hmCG residual biologically, rule out that it tracks per-library conversion-control performance, coverage, or the unresolved-type fraction.

## Reference-masking / mapping artifact (Result 2)

Chromatin is mapped to a hard-masked mm10 with N over **42.5% of autosomal sequence**, while DNA presumably is not. The ~100/144 elements are >2 kb from all transcripts, CAGE starts and CpG islands — exactly the intergenic, often repeat-proximal territory where masking distorts mappability. Focal center-vs-flank enrichment can be produced by mapping topology (unique anchors flanking masked repeats) rather than biology. The unmasked-reference, collapsed-duplicate, and raw/TMM sensitivity analyses you have "in progress" are not optional here — Result 2's novelty stands or falls on them. Also confirm the DNA and chromatin coordinates refer to the same sequence model at these loci.

## Peak-membership underpowers the "outside Polycomb" claim

"70%+ of loss tiles intersect neither tested RING1B nor H2AK119ub peak" and the double-gain shows −7.66 "outside either tested peak list." But those lists come from 3+3 and 6+6 pools — binary peak calls are badly underpowered, so "outside tested peaks" ≠ "no Polycomb." Replace binary membership with **continuous** RING1B / H3K27me3 / H2AK119ub signal as a covariate before concluding the interaction is Polycomb-independent.

## The one mechanism worth testing

The internally coherent, novel hypothesis is: Bap1 loss (less H2AK119ub removal) → expanded H2AK119ub/PRC1 → more H3K27me3 (observed, broad) at bivalent late elements → DNMT3A exclusion (the well-known Polycomb/DNA-methylation antagonism) → failure to gain methylation, with retained H3K4me3. This predicts a *positive* H2AK119ub→methylation-deficit relationship — but you report "H2AK119ub gain in all summits is **positively** associated with modified CG," which is the opposite sign and is an internal tension you should resolve explicitly before advancing the exclusion model.

## Decisive, feasible tests (data only)

1. **Composition-null for everything.** Using the sn accessibility atlas and stage-resolved granule CPM you already cite, estimate per-library granule maturation-state fractions, build the methylation trajectory predicted by a mutant composition shift alone, and ask how much of (a) the loss-set interaction, (b) the matched +6.48, and (c) the 144-site deficit it explains. **This is the test that decides whether the paper is about Bap1 or about cell mixture.** If composition explains most of it, the aggregate observation stays true but the mechanism changes.

2. **Continuous Polycomb predictor vs. stage predictor, head to head.** Regress the tile-level interaction on continuous H2AK119ub/H3K27me3 gain *and* on maturation-stage accessibility. Whichever dominates discriminates Polycomb-exclusion from maturation-delay. This also resolves the sign tension in point above.

3. **Total-only re-derivation + chemistry controls.** Re-report all headline effects in total modified CG; then test whether the 5hmCG residual survives adjustment for conversion-control, coverage, and unresolved-type fraction. If it doesn't, drop the TET framing.

4. **Masking stress test for the 144.** Re-call H3K4me3/ATAC on the unmasked reference with collapsed duplicates; keep only elements stable across references. Report how many of the 100 intergenic sites survive.

5. **Threshold sweep.** Interaction vs. selection cut (10→30). Monotonic growth = mixture leverage warning.

## Errors / things that could undermine the interpretation

- Treating the chromosomal jackknife or 1.49M tiles as replication of a biological effect; the honest n is the pool count.
- The H2AK119ub sign contradiction above.
- Building TET/5hmCG mechanism on a split the method resolves weakly and that external data fail to corroborate.
- Mixing masked (chromatin) and unmasked (DNA) references at the same intergenic coordinates.
- Reading mutant H3K4me3/ATAC "gain" as activation when retention of an immature state fits the accessibility-vs-stage data better.

Net: the matched loss-set interaction is a solid aggregate finding; the Bap1-specific, Polycomb-exclusion, TET-linked mechanistic story is not yet separable from a granule maturation-composition shift plus fragile split chemistry. Test 1 is the one I would run first.
