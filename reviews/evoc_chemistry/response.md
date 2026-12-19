<!-- reviews/evoc_chemistry/response.md -->

I'll give you a direct scientific read. No tools, just the logic.

## The one claim that holds

The best-supported conclusion is narrow and should be stated narrowly: **at developmentally-gaining windows, adult Bap1-mutant granule-lineage DNA shows a reproducible reduction (~1.5 pp per reference SD) in the forward-minus-reverse strand gap of total modification, measured along the DNMT3A-oriented coordinate, with a genuine age interaction.** The support for *this* statement is unusually good for an n=4-pools design:

- It was **prespecified** in direction, in being weaker at P12, and in being majority-M.
- It replicates across **two chemistries on the same 24 mice** (EM −1.484, evoC T −1.506) and across **four independent pairs** (−1.43 to −1.52), with near-identical common-support values (−1.44).
- It is **gain-specific relative to stable sites** (−1.48 vs −0.20) and relative to P12 (−0.113, CI crossing zero).

Everything beyond this — enzyme identity, oxidation vs deposition, chromatin gating, "delayed development" — is weaker or fails.

## Why the strand gap is the right observable

The design's real strength is the **within-site orientation pairing**. The two C positions sit in the same windows, same pools, same coverage, same cells. Taking forward-minus-reverse *within a site* cancels anything that acts equally on both strands: global hypomethylation, coverage depth, library/batch chemistry bias, and — crucially — most cell-type composition drift. That is why a strand gap can survive confounds that would sink a mean-level comparison. The exact match of all five summed count fields between evoC and prior unstranded values confirms the strand split adds no new counting, only partitioning; the BAM-derived positional/strand checks and recovered coefficients from two implementations make a bookkeeping artifact unlikely.

The limit is equally clear: the strand gap is internally controlled only against mixtures whose *components share the same strand asymmetry*. A mutant that shifts the proportion of cell states with **intrinsically different** strand gaps will move the gap for composition reasons. With bulk granule-enriched material, no matched single-cell perturbation, and genotype confounded with Cre (plus possible linked passenger effects), this is the dominant unresolved alternative. Cross-chemistry concordance on the same mice rules out a *chemistry* artifact; it does nothing against *composition*, because it is the same cells both times.

## What the determinant does and does not buy

The cross-product test is the best piece of inferential machinery here. If the mutant were simply the same developmental trajectory read at a different per-site progress value shared by both strands, then **a** (control development) and **b** (adult genotype effect) would be collinear per CpG and the mean determinant would be zero — even with the progress factor varying freely across sites, provided the adult-control term entering **a** and **b** comes from independent estimates so its noise does not self-multiply. You flag that the within-identical-control products cancel; a reviewer should confirm that independence operationally, because if the same adult-control pool feeds both vectors the determinant acquires a spurious bias of known sign.

Granting that, −98.84 [−109.29, −88.39] cleanly rejects a **scalar, strand-shared time-shift**, and normalizing to +29.68 gives −3.33, i.e. roughly the full size of the measured adult gap effect (−3.11). So the effect is essentially *not* explained by "the mutant is younger."

What it does **not** reject, and you correctly disclaim: strand-specific timing, nonlinear timing, and a two-stage methylation/oxidation kinetic where H overshoots. Your own counterexample and the He 7-vs-79-week cerebellum data (smaller gap at older age, both sides gaining — not a match to the Bap1 mean) show that timing models are not uniformly exclude-able, only the simplest one is.

## Mechanism: do not attribute to an enzyme, or to oxidation

Two tempting stories fail on the stated evidence.

**"DNMT3A-directed de novo methylation is impaired."** The orientation scores are collinear — in a DNMT3A-only assay even D1 loads strongly conditional on the others, and the A score correlates with unmethylated-substrate preference. The regression therefore cannot identify the responsible enzyme. "A" is a *coordinate* with a convenient biochemical label, not a measurement of DNMT3A activity. There is no occupancy, flux, or single-duplex data to close this. The honest phrasing is "the DNMT3A-oriented axis," never "DNMT3A."

**"Altered TET oxidation."** This is actively contradicted by two of your own results. First, the aggregate M-gap sign is fragile: conditioning on TM, M goes −2.85→−3.99 when TET favors the same side but +7.46→+5.46 when it opposes — so the M signal is entangled with the TET-oriented axis and cannot be read as a clean methylation vs oxidation decomposition. Second, and more decisively, the share-vs-amount split shows the strand effect is driven by **amount, not share**: H-gap shift −0.415 is −0.479 from amount and only +0.064 [−0.262, 0.390] from the H/T share, and the strand H/T difference barely moves in mutants (+0.14 [−0.16, +0.45]). The oxidation *partition across strands is stable*; what changes is the total-modification allocation. That argues against an oxidation-partitioning mechanism.

But note the amount channel is still not "deposition." T = M + H, and a drop in T amount is equally consistent with less deposition or more complete demethylation/turnover. The defensible mechanistic statement is only: **the weakening is a change in how total modification is allocated between strands, not a change in the oxidation fraction per strand.** That is one real constraint; it does not reach "deposition."

## Stories that fail on their own numbers

- **Chromatin gating (KR vs Ac).** The −17.1 pp / −13.22 pp contrast looks dramatic, but once you match the *changes* in ATAC and other marks it collapses to −4.7, which you label limited support. At strong-A sites T moves the *same direction on both strands* within each group (Ac +5.90/+7.16, KR −13.41/−9.07) — i.e. much of the group difference is a mean/level effect riding along, not a strand phenomenon. The K4/RING-vs-Ac differential gap change (−3.08) is explicitly not claimed to be H-dominated statistically. Treat chromatin-dependence as a hypothesis, not a result.

- **Gain-specific biology.** The warning sign is that a common proportional contraction learned off-target captures **64%** of the cross-sex second moment of the EM gap change, and the fractional decline "need not be larger at gains." The stable-site −0.20 is reassuring but is a single contrast; a majority of the gap-change variance is a global rescaling.

## The single existing-data check that matters most

Recompute the A-oriented gap shift **and the determinant on the already-collected genome-wide 0.5% off-target sample** (equivalently, on the residual after removing the learned common proportional contraction). Because that contraction already explains 64% of the gap-change second moment and may be partly technical, the consequential question is whether the gain effect **exceeds what the global contraction predicts on non-gaining sites**. If the 0.5% background reproduces a comparable per-SD A shift and a similarly signed determinant, the "gains biology" reading reduces to a global proportional/compositional change. If the background is flat there — consistent with the stable-site hint — the gain-specific claim stands. This uses only existing data and directly separates the technical/composition confound from biology, which is exactly the fault line the whole interpretation rests on.

## How to present it

Lead with the observable, not the mechanism: "adult Bap1 deletion reproducibly weakens the DNMT3A-*oriented* strand asymmetry of total CpG modification at developmentally-gaining windows, with a clear age interaction." Report EM as primary and evoC on the same mice as independent replication; show P12 and stable sites as the specificity controls; present the determinant as rejecting a simple shared-scalar time-shift while stating that nonlinear/strand-specific timing and H-overshoot kinetics remain open. State the amount-not-share result as the sole mechanistic constraint. Explicitly decline enzyme attribution (collinear scores) and oxidation attribution (M-sign fragility). Keep the Cre confound, the absence of single-cell/occupancy data, and the global-contraction caveat visible rather than buried.

The result is robust and worth reporting; the mechanism is not yet yours to name.
