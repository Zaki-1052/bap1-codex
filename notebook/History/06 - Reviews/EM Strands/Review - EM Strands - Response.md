<!-- reviews/em_strands/response.md -->

# Independent review: strand-asymmetry decline in Bap1 cKO granule-enriched nuclei (EM-seq test)

## 1. Bottom line

The prespecified prediction held. Adult mutants show a reduced A-aligned strand asymmetry. The reduction is concentrated in developmental gain windows and replicates in both female pairs, which share no animals with the pilot. The numbers support a narrower claim than any enzyme story:

- In Bap1 mutants, at developmental gain windows, the strand carrying the DNMT3A-favoured 8-mer loses modification relative to its partner.
- Neither the measurement scale nor fixed-odds saturation accounts for this.
- It is geometrically unlike normal aging.

What the data cannot yet separate:

- a uniform per-cell change versus a subpopulation in a changed state;
- reduced gain versus increased removal on the favoured strand;
- a DNMT3A-specific signal versus other processes whose context preferences correlate with the A score.

## 2. What the numbers establish

**Precision is not the limiting issue.** The four paired values (−1.524, −1.475, −1.430, −1.506) have SD ≈ 0.041 and SE ≈ 0.021, which reproduces your t(3) interval. With 3 df the SD is poorly estimated; its 95% range is about 0.6–3.7× the point estimate. Even at 3.7× (SD ≈ 0.15), the effect is about 20 SE from zero.

The nonparametric floor is the binding limit. With four pairs, within-pair label exchange allows only 16 sign configurations, so the best exact one-sided p is 1/16. Label exchange on the random background can therefore only show the background is unremarkable; it cannot add strength. The real uncertainty is systematic, from genotype-confounded factors, not sampling.

**The gap decomposition is the most informative result.** Write p = T_f(1−T_o) and q = T_o(1−T_f). Then T_f − T_o = p − q = (p+q)(2π − 1), where π = p/(p+q).

- Saturation drives p+q toward 0 with π fixed.
- A change in site-level odds changes π.

Your symmetric decomposition attributes −2.976 of the −3.205 shrinkage to π and only −0.229 to p+q. Together with the cross-product (log2 −0.316, ≈ −0.22 nats), this says the shrinkage is a change in which strand carries modification, not in how much discordance exists. The cross-product is exactly zero per site under a genotype-invariant odds ratio. Its numerator and denominator are unbiased, because the two strands are different molecules and the two genotypes are different pools.

**The result is not specific to the logit link.** A first-order accumulation model, T = 1 − exp(−kt), makes the hazard ratio invariant rather than the odds ratio. On the strong-A aggregates:

| | Favoured −log(1−T) | Opposite −log(1−T) | k_f/k_o |
|---|---|---|---|
| Control | 1.462 | 1.143 | 1.279 |
| Mutant | 1.319 | 1.132 | 1.166 |

So the favoured hazard falls about 10% and the opposite about 1%. A uniform rate reduction, an earlier time point under that kinetics, or a logistic level shift all fail to match. This uses aggregate means, so repeat it per site as you did for the cross-product. But the qualitative conclusion is unlikely to reverse.

**It is opposite to aging.** In aging, T rises and the gap closes mainly through the disfavoured strand. In Bap1 mutants, T falls slightly (−2.44 at gains) and the favoured strand drops. "Accelerated maturation/saturation" is therefore not an adequate description and should not be emphasised.

## 3. Can a general loss of asymmetry be tested across separate samples?

Yes. The strand labels come from sequence, fixed before any data, and the gap is a within-sample contrast. Global conversion, depth and normalisation differences cancel to first order. What remains are three kinds of bias:

1. **Affine misclassification.** Model T_obs = a + (1−a−b)T, with a = nonconversion and b = failure to protect 5mC.
   - This scales the gap by (1−a−b).
   - A 36% slope decline (1.48/4.07) would need a genotype difference in b of about 0.36. Lambda (~1%) and pUC19 (~98.6%) bound b to the low percent range.
   - Under a true constant odds ratio, the spurious log-OR change is second order: roughly logit shift (~0.13) × the differential compression between strands (a few percent). That is about 0.005 nats against an observed 0.22.
   - Global compression is excluded quantitatively.

2. **Context-specific, genotype-differential chemistry.** EM-seq protects 5mC with TET2, an enzyme with its own sequence preferences. pUC19 is the right probe: it is M.SssI-saturated, so its true gap is about 0, and it measures per-molecule context-dependent failure directly.
   - The genomic consequence is roughly T × the pUC effect, about 0.7×. The CI lower bound of −0.10 therefore caps a technical contribution near −0.07 against −1.48.
   - Two caveats. With 163 dyads, report the spread of A differences in the plasmid relative to the genome: if strong-A contexts are absent, this is extrapolation. And plasmid DNA lacks 5hmC and chromatin-derived fragmentation biases.

3. **The 5hmC/5mC composition shift under unequal protection.** 5hmC is protected efficiently by glucosylation; 5mC depends on TET2 oxidation. Your lab sees m gains and h losses in mutants.
   - An h→m shift of Δ points with 5mC protection failure f lowers observed T by about f·Δ (e.g., 0.03 × 10 = 0.3 points).
   - It affects the gap only through the strand difference in h, so the effect is much smaller.
   - This is too small, but it is a named mechanism by which assay chemistry could interact with genotype. The evoC comparison below tests it directly.

**One required check.** Report the change in the regression constant. Orientation is arbitrary, so a genotype-dependent intercept indicates strand-specific library or mapping bias. The depth-ratio slope (+0.0016) addresses coverage but not state-dependent mappability.

## 4. Competing explanations

**(a) Delay or immature-cell admixture.** OLS on fixed regressors is linear in Y. Under two-component mixing, the slope and mean T therefore mix exactly linearly:
- Δs = ε(s_c − s_ad)
- ΔT = ε(T_c − T_ad)

At gains, Δs/ΔT = −1.48/−2.44 ≈ 0.61 per point. A P12-like component sits about 20–30 points below adult T. It would need s_c ≈ 4.07 − 0.61×(20 to 30) ≈ −8 to −14, a strong reversed asymmetry.

The P12 evoC pools already give s at P12 in these windows. If s_P12 ≥ 0, simple delay or immature dilution is excluded at this effect size. This is the cheapest decisive test available.

Two further points:
- The acetylation-loss subset rises in T (+5.4/+6.6). A dilution toward a less-gained state cannot produce that sign. This is pending the grouping caveat in (d).
- What survives is a mixture with a component at near-adult T but no A asymmetry. For example, ε ≈ 0.3 with a component about 8 points below adult and s_c ≈ −1, or about 66% on both strands at strong-A sites. That is a changed state with symmetric gain. Bulk pools cannot distinguish it from a uniform per-cell change, and it is substantively the same phenomenon localised to a subpopulation. State this as an irreducible ambiguity of the design.

**(b) Loss of favoured-strand 5hmC.** Normal 8-week nanopore gives an H slope of about 1.37. A proportional h loss of fraction r reduces the T slope by about 1.37r, so −1.48 is unreachable even at r = 1 unless adult h asymmetry is larger in this assay or strain. A pure h→m conversion leaves T unchanged.

The 5mC compartment must therefore carry most of the decline. This is directly checkable with evoC m and h on the same pools.

**(c) A collinear score structure.** Changes in the A coefficient are partial. TM (+0.754) and D1 (−0.567) moved by amounts comparable to A. If the strand differences in A and TM are correlated, mass can transfer between coefficients.

Report:
- the score-difference covariance;
- the univariate A change;
- a joint Wald test;
- coefficients per SD of the strand difference, which is √(2(1−r_s)) times the single-orientation SD.

The units otherwise make A versus TM magnitudes non-comparable.

**(d) Circular chromatin grouping.** K4/RING and acetylation-loss groups use mutant marks. H3K4me3 and DNA methylation are mutually exclusive, so grouping partly on outcome enriches for T loss. Selection on the level of loss does not by itself create favoured-strand selectivity, because the sum and difference of independent equal-variance strands are uncorrelated. But when strand depths differ they become correlated, and saturation interacts with level.

Redo the grouping with control-only marks, ideally from the other batch, before giving the −1.20 group difference any weight.

**(e) Transgene and Cre confound.** The pUC19 artefact comes from genotype-exclusive reads. That implies controls lack the transgene, so "genotype" equals Bap1 loss plus Cre/transgene presence. Math1-Cre activity in proliferating GNPs could alter maturation independently of Bap1.

Existing data cannot separate this unless some controls carry Cre. Also confirm that no other transgene-derived segment (enhancer, promoter, polyA) maps to retained autosomal windows: blast the junction-flanking reads.

**(f) Enzyme attribution.** The A score is an in-vitro 8-mer preference. It may correlate with nucleosome rotational positioning, TF footprints and local CpG density. The +21 bp shift is only one decoy.

The additive/residual split is the most specific handle. Additive single-base effects correlate with many generic properties; the epistatic residual is closer to a DNMT3A fingerprint. Aging and the Dnmt3a cKO shrink mostly in the additive part, with the residual about 1/5. If Bap1 follows the same split, the residual change should be about −0.3, which is detectable at SE ≈ 0.03. Pre-state this before computing, since the split itself was post hoc.

## 5. Strongest falsifications of a distinctive, sequence-aligned response

1. **Total-change matching on the background.** Take random-background and stable CpGs matched on control (T_f, T_o) and on mutant−control change in the strand mean. If their favoured-strand excess equals that in gain windows, the response is a general level-change rule, not specific to gain windows. Matching on the sum does not bias the difference when depths are comparable; weight by depth balance otherwise.
   - The "elsewhere" group already argues against a pure level rule: favoured −3.07, opposite +0.16, cross-product −0.326 with little net change. This is the strongest current evidence for distinctiveness.

2. **Rank-1 trajectory test.** Build the vector of coefficient changes across strata: A-strength bins × screens × control-only chromatin groups × {A-additive, A-residual, B, TM, D1, +21, constant}. Test whether the Bap1 vector is proportional to the reversed P12→adult control displacement on the same features. Distinctiveness requires a residual orthogonal to every delay or saturation direction you can construct.

3. **Span test against aging and cKO.** Project onto aging and cKO vectors, propagating their uncertainty. He has two mice per age and Li has two pools per group in a different tissue, so these reference vectors dominate the error. A Bap1 vector inside the span within reference noise falsifies distinctiveness. Not being inside it is weak evidence given that noise.
   - Also note that in the (favoured, opposite) plane any two non-collinear directions span everything. Use the high-dimensional feature vector, not the 2-D plane.

4. **Cross-assay replication on the same pools.** The screen used the other evoC batch, so the measured pairs' own evoC is independent of selection.
   - Compute the A-slope change in evoC T, m and h, and cross-assay cross-products: p from EM, q from evoC. This removes shared-chemistry error.
   - EM and WGBS also differ on 5fC/5caC, which EM reads as modified and WGBS as unmodified. Comparing the four pilot males' WGBS with the corresponding EM pools gives a crude oxidation-product check.
   - Failure to replicate in evoC would be the most damaging single outcome.

## 6. Comments on the planned analyses

- **Reference mixture.** The 7.03 vs 17.25 comparison concerns mean T. Run the sensitivity on strand slopes: the maximum |Δs| reachable is ε × max(s_ref − s_ad) at the ε implied by ΔT. If the mature classes all carry A-aligned asymmetry, no mixture of them removes it without moving level.
- **P7/P21 counts.** These pin down s_c and T_c for the immature candidate in (a). Report s_c directly; the line-constraint above turns it into a yes/no.
- **Projection and label exchange.** See points 3 and 1 in section 5, and the 1/16 floor in section 2.

## 7. Overlooked consequences

- **Hemimodification bound.** With no duplex data, any dyad's hemimodified fraction is at least |T_f − T_o|. A gap of about 8.7 points at strong-A gain sites in controls implies at least ~9% hemimodified dyads persisting in largely postmitotic cells, falling to at least ~5.5% in mutants. That bounds what the maintenance system tolerates, and the D1 coefficient change (−0.567) should be read in that light. The upper bound is min(T_f + T_o, 2 − T_f − T_o).
- **Same level, different strand distribution.** If the "elsewhere" pattern holds, mutants can show unchanged total T with redistributed strand modification. Strand-collapsed DMR analyses will miss it, and strand-collapsed analyses in the lab's prior work could mislabel it.
- **Effect size relative to the cKO.** The decline is 36% of the slope; the cKO lost about 100% with a 31-point T loss. So the Bap1 effect per point of T change is far larger than in the cKO. That fits a redistributive process better than a simple dose reduction of one enzyme.
- **Multiplicity.** Only the decline, and gain > stable, were preregistered. Label the chromatin subsets, link-function analyses and A split as exploratory.

## 8. What this sampling can and cannot deliver

**Can deliver:**
- a precise, out-of-pilot replicated population-average effect in these four sex/batch pairs;
- scale-robust evidence of an odds or direction change;
- exclusion of global measurement compression;
- exclusion, via P12, of simple delay at this magnitude.

**Cannot deliver:**
- a per-cell versus subpopulation distinction (the 96-nucleus data are normal-only);
- deposition versus removal (no time series, one juvenile snapshot);
- duplex structure;
- separation of Bap1 from Cre/transgene effects;
- enzyme identity.

The defensible headline is a sequence-aligned, favoured-strand-specific loss in a defined window class, phenotypically similar in direction to Dnmt3a loss and unlike aging. The cause should remain open.
