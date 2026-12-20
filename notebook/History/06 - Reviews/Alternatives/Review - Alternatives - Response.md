<!-- reviews/alternatives/response.md -->

# Review for Astra — Bap1 granule-lineage epigenomics

## What is genuinely informative

**1. The spatial contrast at closing chromatin is the robust core.** The finding that genotype effect on classified methylation is strongly positive at centers of lost-accessibility regions and much weaker (and 5hmC-reversed) at flanks is internally consistent, offset-invariant, and replicated across the WGBS pilot. Because the center-versus-flank comparison is made within the same regions and the same libraries, it is insulated from most composition and cohort-mismatch problems. I would trust the *qualitative* claim that closing cores gain combined modification relative to their own flanks.

**2. The orthogonal decoupling of sum and share is biologically suggestive.** ΔH2AK119ub tracking Δsum (.42) while ΔHi-C PC1 tracks Δshare (.437), with the cross terms near zero, is a genuine structural result: it implies two separable processes — a PR-DUB/PRC1 axis coupled to total methylation deposition, and a compartment axis coupled to the oxidation state. Given Bap1 is the H2AK119ub deubiquitinase, the ubiquitin–sum link is the most mechanistically coherent thread you have.

**3. The mixture infeasibility, read narrowly, is informative.** That a 12-class linear program with a free offset cannot fit all four measures within library margins does argue that *the represented mature classes* cannot reproduce the pattern by reweighting alone. That is a real and useful negative.

## What must be qualified

**The confidence intervals are almost certainly far too narrow.** [14.40, 14.96] on a 14.68-point contrast implies enormous effective sample size, but you have four sex-by-batch library pairs and some pooled DNA. If these intervals derive from treating CpGs or positions as independent replicates, they are pseudoreplicated: the biological n is ~4, overdispersion is unmodeled, and the per-position count files are still pending. Until you have beta-binomial (or library-level permutation) intervals, treat every tight bracket here as a precision illusion. Averaging per-library *fractions* at common CpGs compounds this — it upweights low-coverage sites and discards the count structure you would need for honest error.

**Pooling P12 and adult libraries into one 16-library average is risky given your own maturation signal.** P12 RNA shows elevated cycling and depressed maturation markers; the acetylation late/early contrast flips between ages. If the spatial methylation contrast is partly an age-composition artifact of mixing technically-different P12 and adult runs, that would masquerade as a genotype effect. Keep ages separate throughout and show the contrast survives within adult alone.

**Sum and share are mathematically coupled.** share = 5hmC/(5mC+5hmC). A sum change at fixed 5hmC moves share mechanically, so the sum/share orthogonality could be partly arithmetic plus differing noise structure rather than two independent biological axes. Interpret the ubiquitin/PC1 split only after re-running it on *absolute* 5mC and 5hmC densities.

## What I would reject as currently framed

**The claim that composition is ruled out, therefore the change is within-cell remodeling.** This is the result most likely to mislead the lab, and the reason is in your own numbers. The granule methylation signature collapses from 9.9 pp to 0.2 pp when you exclude ±2 kb around the WT-study DHSs and tested summits — i.e. essentially the entire cell-type-discriminating signal lives in exactly the loci under test. The class set that excludes those loci predicts 0.18 pp at closing centers against +12.09 measured. Read correctly, this does **not** show composition is irrelevant; it shows the reference is *silent* where the action is. The mixture LP is only as good as the reference means at the tested positions, and those are precisely the positions whose signatures are either poorly covered or themselves plausibly remodeled.

**The "≥53% of DNA must change origin" bound is void if the relevant state is off-panel.** That bound is set by the 27.53-point max–min within-class contrast across *the 12 classes present*. Your reference is adult male P56–63 with no microglia and, critically, **no young/immature states**. This is a granule-lineage knockout showing an immaturity transcriptional signature. The most parsimonious alternative to both "pure mature-class reweighting" and "within-cell remodeling" is a **shift in granule maturation state** — an immature granule methylome that is not in the atlas at all. Such a state would fail the LP (it is not a mixture of the 12 classes) *and* would not be "within-cell remodeling" in the sense the lab wants to claim. The mixture test cannot separate these, and you correctly note it "cannot prove the alternative is within-cell remodeling." I would elevate that caveat to the headline. This maturation-state confound is the overlooked mechanism.

## Chemistry and sequence caveats

evoC enzymatic conversion efficiency depends on local sequence and secondary structure; DHS centers and their flanks differ systematically in CpG density and GC content, so a center-versus-flank contrast can be partly a conversion-efficiency gradient rather than biology. The unclassified modified calls (a few tenths of a percent) and P12/adult technical differences add floor-level artifact. Because 5hmC in *closing* chromatin is unusual and your adult RNA shows no Tet1–3 decrease, the +5.15 5hmC at closing centers deserves a chemistry control before it is interpreted as oxidation biology.

## The two decisive in-data tests I would run

**(A) Per-type center-versus-flank structure in the 391-nucleus reference.** Compute, within *each* reference class, the center-minus-flank methylation at the tested closing cores. If *every* class — granule, other neurons, glia — shows a strong positive center-flank gradient, then the contrast you see is a generic sequence/coverage/chemistry feature of these loci, not a Bap1 effect, and composition cannot matter because it is invariant across types. If only granule shows it, that both validates biology and sharpens the composition argument. This single test discriminates "chemistry/sequence artifact" from "genotype-driven remodeling" using data you already have, and it does so *at the loci that actually carry the signal* rather than at the off-panel markers.

**(B) CpG-density- and baseline-accessibility-matched negative-control regions.** Draw regions not called as ATAC-changed but matched on CpG density, GC, and baseline accessibility, and test whether the +14.68 center-flank genotype contrast survives. If a comparable contrast appears in matched non-changed regions, it is a selection/chemistry artifact; if it is specific to the ATAC-loss set, the association with closing is real.

I would also prioritize obtaining the adult per-position counts so the whole thing can be modeled at library level with proper overdispersion — this is the fastest route to CIs you can defend.

## Bottom line

Trust: the within-region center-flank gradient and the ubiquitin–sum / PC1–share decoupling, as *associations*. Qualify: all interval estimates, the age-pooled averaging, and the sum/share split pending absolute densities. Reject (as stated): any inference that composition has been excluded and therefore within-cell remodeling is demonstrated — the signal is confined to the loci where the reference is blind, and an off-panel immature-granule state fits every observation without invoking cell-autonomous DNA-mark remodeling. That overread is the one that could seriously mislead the lab. None of the regional correlations, however cross-validated, establish causal direction; they remain compatible with compositional and technical sources.
