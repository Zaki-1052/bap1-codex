<!-- reviews/integrated/response.md -->

To the primary investigator — critique, not verification.

## Strongest defensible integrated claim

The claim I would be willing to defend reads roughly: *In adult (not P12) granule-enriched cerebellum, Bap1 loss is associated with a reproducible aggregate shift in CpG modification at sites of ordinary developmental gain, including a pre-specified, cross-validated weakening of strand/sequence (8-mer) asymmetry of order ~1.5 percentage points per SD, consistent with altered de novo methylation patterning.* That statement is supported by (a) a frozen predictor tested on later-arriving EM-seq/evoC counts, (b) consistency across all four sex×batch contrasts (−1.43 to −1.52) and a second prediction (−1.506), and (c) independent implementations and count reconciliation. Everything beyond this — magnitude of the mean gap, opposite-direction dichotomy, enzyme identity, mediation, same-molecule coordination, developmental trajectory, transcription-elongation coupling — is weaker than its current presentation.

Note that even here the defensible core is the *strand-asymmetry* result, not the mean-level result, precisely because the strand analysis was pre-registered and is a within-site contrast less exposed to the composition problem below.

## The decisive conceptual/mathematical issue: composition weighting

The single thing most likely to materially change the claims is cell-composition (mixture) confounding, and you have already half-exposed it. The unweighted ~17-point gap "exceeds the span of measured contrasts across external cerebellar cell classes and P7/P21 profiles under common mixture weights," and there is "no general mixture exclusion." That is the tell: a difference larger than any single-cell-class contrast, arising in *bulk granule-enriched* pools whose granule maturation/proportion is plausibly altered by the perturbation itself, is exactly what a composition shift produces without any per-cell change. The fact that under external reference, added control matching, and ATAC balancing the separation "shrinks to ~5 points" and "little evidence of opposite signs" is consistent with most of the headline being composition- and covariate-driven. So:

- The observation "adult pools differ in modified-CG at gain sites" survives.
- The explanatory layer — that this reflects a per-cell, genotype-intrinsic DNA-modification program with *opposing* directions in KR vs Ac subgroups — is not safe. The opposite-sign finding in particular collapses under adjustment and should not anchor the report.

This cleanly separates observation from model: I am not challenging that a difference exists; I am challenging that ~17 points and bidirectionality describe a cell-level biological effect.

## Repeated observations are not independent replicates

The design reuses biological material heavily: the same 24 adult donors for EM and evoC, 12 of them also in H3K36me2/3, the 4 WGBS males nested inside, and the "8 repeated assignments of the same pools" produced by rotating batch and swapping the estimation sex. These are re-randomizations and remaps of shared DNA, not new animals. Consequently:

- Apparent reproducibility across the 8 assignments, and the 1779/2433 and 978/2433 pair counts, largely re-describe one dataset.
- The tight intervals (gap −13.22 [−13.83, −12.61]; interaction −1.326 [−1.463, −1.189]) are implausible as *biological* uncertainty at n≈3–4 pools/genotype/age. They appear to be locus-level precision (tens of thousands of CpGs) masquerading as animal-level confidence. Conflating locus count with biological n is the most consequential presentation error in the report.

Conversely, the one genuinely independent handle — "independent arm selection by disjoint chromatin library collections" — reproduces the *mean* separation but "many threshold calls do not repeat." Read honestly, that says the aggregate marginal effect is real while the thresholded locus set is not. Locus-prevalence statements (83834 gains; KR 3138, Ac 7037, 121 both; the 16471/19085 Ub split) should therefore be presented as unstable selections, not as a stable catalogue.

## Developmental change is confounded, not demonstrated

P12 is "confounded with preparation series," and other ages carry collection variability, with cross-sectional sampling throughout. The attractive pattern — small/absent effects at P12 (strand −0.113; mean −0.70 vs +1.65) amplifying by adulthood (strand −1.506; −8.76 vs +4.46) — is exactly colinear with the prep-series and age confounds. The adult-specificity of the strand effect is intriguing, but you cannot presently distinguish "effect emerges developmentally" from "P12 pools differ by preparation." State it as adult-observed, with the P12 null uninterpretable, not as a developmental trajectory. The T=31%→64% maturation is a backdrop, not evidence of genotype-by-age interaction.

## Enzyme hypotheses: withdraw attribution

- **H2AK119ub → DNMT3A1 recruitment (Section 2).** This is correlational, and your own matched analysis argues against mediation: at equal adult Ub shift (+0.406) and balanced control Ub/normal DNA, the T effects are still opposite (−8.62 vs +6.28). If Ub level does not track the DNA change once matched, Ub is not plausibly the proximate cause. "Cannot infer mediation" is correct and should be stated as a negative, not a hedge.
- **TET impairment.** Unsupported: no convincing adult decrease in Tet1/2/3; Dnmt1 is *higher*. The TET limb should be dropped or flagged as contradicted by expression.
- **DNMT3A sequence-preference loss (Section 3).** The directional effect is real; the enzyme attribution is not — "DNMT3A-only reaction fits a DNMT1 term," reference scores covary, alternatives give similar direction. "No enzyme attribution" is the right conclusion and should be stated plainly, not left implicit after naming DNMT3A1 prominently.

The external Nestin-Cre Dnmt3a deletion (2+2, whole cerebellum, different stage, sites "not specifically matched") is suggestive context at best and cannot be used to license the enzyme model in your population.

## Same-cell / same-molecule interpretation: not observed

"No observation of two cytosines on one individual duplex." The "same-site direct interaction" and the two-variable movement-vector construction are built from aggregate, population strand counts, not single molecules or single cells. Therefore any phrasing implying coordinated within-allele or within-cell behavior is unsupported. The strand asymmetry is a population-average sequence-context property; keep the language at that level.

## The determinant test rejects a strawman

The necessary-condition check (determinant of the two movement vectors averaging 0; empirical −98.84 [−109, −88]) rejects the model that each locus slides straight along its own normal developmental line. Two cautions: (1) the alternative to "straight shift" is "nonlinear/locus-specific developmental progression," which is the biological default — rejecting linearity is not positive evidence for a specific mechanism; you already list nonlinear age progression and recovery biases as live. (2) You note "terms involving the same adult control twice cancel at each site," which is the right worry (shared-control noise could bias the null expectation away from 0); please confirm that the stated null for the determinant is derived *with* that reuse, not assumed to be exactly 0. The fact that a cross-chromosome multiplier reduces the main discrepancy "but not the one in H" suggests the residual lives in the 5hmCG axis and may be a recovery/assay artifact rather than biology.

## Section 4: downgrade the transcription-coupling story

- The enhancer-dense contact preference "grows ~54% in both groups," with a ~6% deficit present at both ages — this is not a mutant-specific effect and cannot be offered as a cause of RNA loss; you correctly say none is established.
- The intron-vs-junction signal (0.057 → +0.032 log2/SD after covariate adjustment, and the "scaled correlation advantage… vanishes after allowance for repeatability and average RNA") is essentially adjusted away. Do not present it as evidence of altered elongation/intron retention; there is no direct initiation/elongation measure.
- The 760-gene / 35-of-44 vs 213-of-716 enrichment is a selected-panel contrast and rests on K36me3, for which you flag antibody specificity concerns in silent chromatin, plus only 21 "supported" H3K27me3 increases. Present as a hypothesis-generating association, not a mechanism. The modest "single global distance is inadequate" conclusion is defensible; the specific gene-body model is not.

## What to downgrade or withdraw

- Withdraw: DNMT3A1-recruitment causal claim, TET-impairment claim, enzyme attribution for strand asymmetry, any same-cell/same-duplex coordination language, the elongation/intron-retention interpretation.
- Downgrade to adjustment-dependent/selected: the ~17-point gap (report ~5 after adjustment), the KR-vs-Ac opposite-sign result, all thresholded locus counts and prevalences, the enhancer-contact-to-RNA link.
- Reframe: all P12-vs-adult "developmental" statements as cross-sectional and confounded; all "repeated"/CI statements with biological n made explicit.

## Two decisive, feasible checks (reanalysis only)

1. **Composition adjustment on existing data.** Using the external single-nucleus A/B study and the P7/P21 cell-class profiles already in hand, deconvolve each DNA pool and re-estimate the adult mean gap and the opposite-sign subgroup result at matched inferred granule fraction. The specific prediction: if the 17→5 shrinkage continues toward ~0 and the sign reversal disappears under full deconvolution, the mean-level claim is composition, not per-cell biology. This directly adjudicates the central confound with no new animals.

2. **Biological-replicate error model + leave-one-pool-out.** Re-fit the headline effects (adult gap; the −1.5 pp/SD strand slope) in a mixed model with pool/donor as the random unit, explicitly encoding donor sharing across EM/evoC/H3K36 so variance is not double-counted, and report leave-one-pool-out and leave-one-batch-out ranges. Prediction worth testing: the strand-asymmetry effect should survive LOPO (that is its strength); the mean gap's interval should widen substantially, confirming the locus-vs-animal conflation.

If the strand result survives (1) and (2), it is your publishable core. The mean-level and mechanistic narrative, as currently weighted, is selected and should be presented as exploratory.
