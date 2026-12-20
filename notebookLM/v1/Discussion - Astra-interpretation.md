I think the most interesting result is that **BAP1 loss weakens the normal relationship between DNA sequence and strand-specific modification during neuronal maturation, even at loci where the mutant gains methylation overall.**

That last part substantially changes how I'd think about the mechanism. It suggests that whatever determines *how much* modification accumulates at a locus can be partly separated from whatever determines *which strand* preferentially acquires or retains it.

I went through [Cole’s discussion](https://ferguson-lab-hq.slack.com/archives/C09UUA4MBPD/p1797719012885279), the [December 18 strand analysis](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797653347736239), the [cross-chromatin comparison](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797667907734419), and the [December 19 synthesis](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797744595895389). I'm interpreting the reported calculations here. I haven't independently recomputed them from the sequencing files.

## 1. What I would explain to Cole first

The intuitive starting point is that a CpG is symmetric, but the sequence surrounding it usually isn't.

Consider this hypothetical duplex.

```text
5′ — A T C G G A — 3′
3′ — T A G C C T — 5′
```

Read each strand in its own 5′→3′ direction, and the enzyme encounters two different substrates.

```text
5′ — A T C G G A — 3′
5′ — T C C G A T — 3′
```

DNMT3A has experimentally established preferences for the nucleotides surrounding its target cytosine. In vitro, it can methylate the two strands of the same CpG at different efficiencies. TET enzymes have flanking-sequence preferences of their own, which complicates things considerably. [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC133553/?utm_source=chatgpt.com)

Your analysis effectively asks whether those biochemical preferences leave a detectable signature in the mature neuronal methylome.

For each CpG, you have two quantities of interest.

\[
X_i=S_{\mathrm{DNMT3A},+}-S_{\mathrm{DNMT3A},-}
\]

\[
Y_i=M_{i,+}-M_{i,-}
\]

Here, \(X\) represents the predicted difference in sequence preference, and \(Y\) represents the observed difference in modification. The regression slope tells you how strongly the observed strand difference follows the predicted preference.

The really elegant thing about this comparison is that the two cytosines occupy essentially the same genomic location. They share the same broad chromatin environment, gene annotation and developmental history. You're exploiting an internal comparison within a CpG, which removes a substantial amount of the variation you'd encounter comparing unrelated loci.

And in the [EM-seq results](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797649873624889), that relationship is remarkably consistent.

| Adult EM-seq | Strand preference slope |
|---|---:|
| Control | 4.06 pp/SD |
| Bap1 mutant | 2.58 pp/SD |
| Genotype difference | −1.48 pp/SD |
| Relative attenuation | **36.5%** |

The four matched comparisons gave reductions of 1.52, 1.47, 1.43 and 1.51 percentage points. At developmentally stable sites, the reduction was only 0.20.

And specifically at strongly sequence-favored CpGs, the favored strand lost 3.57 points of modification while the opposite strand lost only 0.37.

That's probably the most intuitive result to show Cole first. The regression is the formalization of that observation.

There is no universal plus-strand or minus-strand preference here. Which strand is favored changes from CpG to CpG according to its sequence.

## 2. The developmental result is more informative than the adult result alone

The evoC decomposition is where the biology gets especially interesting.

| Adult genotype effect | Change in strand slope |
|---|---:|
| EM-seq total modified CG | −1.48 |
| evoC total modified CG | −1.51 |
| ↳ 5mCG | −1.00 |
| ↳ 5hmCG | −0.50 |
| ↳ Untyped | <0.01 in magnitude |

All values are percentage points per score SD, with rounding.

Restricting the analysis to the same CpGs across pools gives a genotype difference of **−0.12 at P12 and −1.44 in adulthood**.

So the adult phenotype appears to be largely an alteration in the acquisition of a developmental pattern.

But here's the part I initially would have found counterintuitive. According to the evoC analysis, most of the normal developmental increase in strand preference comes from 5hmCG. In mutants, that 5hmCG component continues to develop, while the 5mCG component barely grows.

Those observations are compatible because they answer different questions.

- Which chemical species accounts for most of the normal developmental change?
- Which chemical species accounts for most of the difference between mutant and control adults?

The answer to the first is 5hmCG. The answer to the second is 5mCG.

That distinction matters enormously when assigning a mechanism.

There's also unusually relevant primary literature here. A [2016 Neuron study](https://pubmed.ncbi.nlm.nih.gov/26711116/) specifically examined developing **cerebellar granule cells**. Tet expression increased during circuit formation, increasing TET activity enhanced 5hmC at developmentally relevant genes, and Tet1/Tet3 knockdown impaired dendritic arborization. This is precisely the developmental context in which you'd expect hydroxymethylation to become biologically informative. [pubmed.ncbi.nlm.nih.gov](https://pubmed.ncbi.nlm.nih.gov/26711116/?utm_source=chatgpt.com)

So I would take the emergence of the strand phenotype during maturation quite seriously. I would also be wary of interpreting it as an enzyme-specific defect before accounting for neuronal maturation itself.

## 3. DNMT3A versus TET

The key is to think about the measurements as concentrations along a biochemical pathway.

```mermaid
flowchart LR
    C["C"] -->|DNMT3A| M["5mC"]
    M -->|TET| H["5hmC"]
    H -->|TET| F["5fC / 5caC"]
    F -->|TDG and repair| C
```

The amount of 5hmC you observe depends on how quickly it's produced, how much substrate is available and how quickly it's subsequently oxidized or removed.

A low concentration of 5hmC therefore has several possible explanations, some of which imply opposite changes in TET activity.

### Hypothesis A — Altered DNMT3A recruitment or deposition

There is a very attractive molecular connection between BAP1 and DNMT3A.

BAP1 removes H2AK119ub. Loss of BAP1 can redistribute this modification across chromatin, including into normally active regions. DNMT3A1 has an N-terminal domain that recognizes H2AK119ub-containing nucleosomes. Both parts of that proposed connection have experimental support. [ScienceDirect](https://www.sciencedirect.com/science/article/pii/S1097276521005001?utm_source=chatgpt.com)

That gives you a plausible chain.

\[
\text{BAP1 loss}
\rightarrow
\text{altered H2AK119ub distribution}
\rightarrow
\text{altered DNMT3A1 localization}
\rightarrow
\text{altered DNA modification}
\]

But I found a particularly important qualification in the structural literature. Wapenaar et al. found that H2AK119ub promoted DNMT3A1 interaction with nucleosomes **without directly stimulating its catalytic activity** in their biochemical system. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC11624362/?utm_source=chatgpt.com)

So recruitment, productive engagement with DNA and methylation output are separable.

That opens up a more interesting model than simply expecting more H2AK119ub to produce more methylation everywhere. DNMT3A1 could redistribute toward newly ubiquitinated chromatin while becoming less available elsewhere, or encounter environments that permit binding but restrict productive catalysis.

The H3K4me3 results are relevant here, too. DNMT3A's ADD domain recognizes unmethylated H3K4, and altering that recognition experimentally changes where methylation is deposited. Increasing H3K4me3 could therefore oppose productive DNMT3A engagement despite increased H2AK119ub. [pubmed.ncbi.nlm.nih.gov](https://pubmed.ncbi.nlm.nih.gov/26073541/?utm_source=chatgpt.com)

The strand data give this family of explanations some support. Reduced preferential deposition of 5mC would also reduce the supply of preferentially distributed substrate available to TET, naturally propagating an attenuated signal into 5hmC.

**My reservation is that altered recruitment alone doesn't explain why sequence discrimination weakens even where total modification increases.** That requires another piece of the mechanism.

### Hypothesis B — Altered TET oxidation or turnover

Suppose DNMT3A deposits methylation normally, but TET-mediated oxidation changes.

The simplest version, reduced conversion of 5mC to 5hmC, predicts accumulation of 5mC alongside a reduction in 5hmC. Holding everything else constant, the first oxidation step conserves their sum.

\[
M_{\mathrm{total}}=M_{\mathrm{5mC}}+M_{\mathrm{5hmC}}
\]

That makes a pure redistribution between those two chemical states a poor explanation for your total strand-slope reduction. Both components contribute negatively to the adult genotype difference.

However, TET can continue oxidizing 5hmC. In a beautiful [2021 study of developing Purkinje neurons](https://pubmed.ncbi.nlm.nih.gov/34919053/), Stoyanova et al. demonstrated that deleting all three Tet enzymes prevented developmental loss of both 5mC and 5hmC at particular regulatory regions and gene bodies. Active demethylation can therefore remove both measured species in postmitotic neurons. [pubmed.ncbi.nlm.nih.gov](https://pubmed.ncbi.nlm.nih.gov/34919053/?utm_source=chatgpt.com)

That keeps increased downstream oxidation or altered TET targeting firmly in contention.

The December 19 audit also found no evidence for a general decrease in adult Tet transcripts. That weakens a straightforward transcriptional explanation while leaving localization, catalytic activity, developmental timing and substrate availability unresolved.

There's an additional complication. Both DNMT3A and TET recognize sequence context. A CpG that scores highly for DNMT3A preference might also score highly for TET preference. An association with the DNMT3A score alone cannot establish which enzyme generated the observed difference.

**This is where I think the most discriminating existing-data analysis lies.**

Find CpGs where the two enzymes' sequence preferences disagree.

## 4. Why the opposite chromatin responses matter so much

The [December 19 comparison](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797667907734419) is arguably the strongest challenge to a simple enzyme-abundance model.

Both groups normally progress from approximately 31% to 64% modified CG.

| Chromatin response | Adult control | Adult mutant | Strand advantage |
|---|---:|---:|---|
| H3K4me3 and RING1B increase | ~64% | ~55% | Weaker |
| H3K27ac decreases | ~64% | ~69% | Weaker |

The matched comparisons on H2AK119ub gains gave approximately −7.46 and +7.36 points, respectively. The exact magnitudes were sensitive to additional matching choices, so I'd treat those as selected contrasts.

The shared strand direction is fascinating because you can mathematically separate two properties of each CpG.

\[
\text{Mean modification}=\frac{M_F+M_O}{2}
\]

\[
\text{Directional difference}=M_F-M_O
\]

Here \(F\) is the favored strand and \(O\) the opposite strand.

Consider an illustrative example with invented values.

| | Favored | Opposite | Mean | Gap |
|---|---:|---:|---:|---:|
| Control | 68% | 60% | 64% | 8 pp |
| Hypomodified mutant | 57% | 53% | 55% | 4 pp |
| Hypermodified mutant | 71% | 67% | 69% | 4 pp |

In the hypermodified group, the favored strand can actually gain methylation while losing its relative advantage.

That makes me particularly interested in whether BAP1 loss changes the balance between preferential and relatively nonselective modification processes.

One fairly simple competing explanation deserves testing before invoking a new targeting mechanism. **Saturation can compress strand differences.** If both strands approach 100% modification, there's progressively less room for their absolute difference to grow. There is a corresponding floor effect near zero.

That could explain some attenuation in hypermodified regions. Explaining both directions would require examining the underlying CpG-level distributions, especially since a regional mean of 64% could represent very different mixtures of almost fully modified and almost unmodified sites.

I'd want to see whether the attenuation survives conditioning on expected modification level, with an appropriate nonlinear model and an independently estimated baseline.

## 5. The December 19 synthesis adds another layer

The result about the 584 highly acetylated genes initially sounds contradictory.

Across genes, the normal 5hmCG gap narrows. Within those highly acetylated genes, it widens.

At their most acetylated positions, mutants lose only 0.87 percentage points of 5hmCG, compared with 2.66 points at the least acetylated positions. Yet the more acetylated positions experience a larger decline in the hydroxymethylated fraction of modified CG.

The arithmetic explains how.

\[
\underbrace{H}_{\text{absolute 5hmCG}}
=
\underbrace{(M+H)}_{\text{total modified CG}}
\times
\underbrace{\frac{H}{M+H}}_{\text{5hmCG share}}
\]

A local increase in total modification can compensate for a declining hydroxymethylated fraction.

For example, a position could move from 60% modified CG with a 30% hydroxymethylated share to 75% modified CG with a 23% share. Absolute 5hmCG would barely change, from 18% to 17.25%, despite a substantial change in composition.

This makes absolute 5hmCG alone a potentially misleading proxy for TET activity. The fraction is also substrate-dependent and cannot directly measure enzymatic flux.

What I find biologically compelling is that the between-gene and within-gene results suggest regulatory processes operating at different spatial scales. A gene can experience a broad developmental disruption while particular regulatory elements within it undergo additional local changes.

That fits the [earlier Phase 2 comparison](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797733735718289), where H3K27ac loss was associated with approximately 3.5 additional points of modified CG at accessible centers regardless of the H2AK119ub response category. The association with higher H2AK119ub was closer to zero at the centers and approximately +1.2 points one to two kilobases away.

I'd consequently resist making H2AK119ub-mediated DNMT3A recruitment the sole organizing explanation for the entire phenotype.

## 6. Are these hemimethylated CpGs?

This is a surprisingly important distinction, and there's a little more you can say mathematically than the usual warning about bulk sequencing suggests.

Imagine you measure 60% modification on the favored strand and 40% on the opposite strand.

Two very different populations of DNA molecules could generate those measurements.

| Molecular configuration | Population A | Population B |
|---|---:|---:|
| Both modified | 40% | 0% |
| Favored only | 20% | 60% |
| Opposite only | 0% | 40% |
| Neither modified | 40% | 0% |
| **Total asymmetric molecules** | **20%** | **100%** |

Both populations give identical strand averages.

If the two strands are unbiased samples of the same underlying duplex population, then

\[
P(F)-P(O)
=
P(F\text{ only})-P(O\text{ only}).
\]

Consequently,

\[
P(\text{asymmetric duplex})
\geq |P(F)-P(O)|.
\]

A genuine marginal strand difference implies some molecular asymmetry under those assumptions. What remains unidentified is its prevalence and distribution.

And crucially, **a smaller strand difference in mutants does not establish that mutants have fewer hemimethylated molecules.** They could have more asymmetric molecules distributed more evenly between the two orientations.

For evoC, the distinction gets richer still. A duplex carrying 5mC on one strand and 5hmC on the other is chemically asymmetric while being fully modified according to EM-seq.

Resolving that requires preserving the relationship between complementary strands of individual molecules. Hairpin bisulfite approaches establish the principle for paired-strand measurements, although distinguishing 5mC from 5hmC also requires modification-resolving chemistry. [pubmed.ncbi.nlm.nih.gov](https://pubmed.ncbi.nlm.nih.gov/29224164/?utm_source=chatgpt.com)

## 7. How much confidence should we put in the agreement?

I would separate three kinds of evidence.

**Technical reproducibility is excellent.** The original merged counts were reconstructed across 211,420 sites in 16 libraries. The reported R and Python implementations agreed across 384 fits. The direction survives common-CpG restrictions.

**Cross-assay agreement is strong at the aggregate level.** The −1.48 and −1.51 estimates are remarkably close. The EM-seq result also generated a successful prediction about the subsequently extracted evoC strand measurements. That substantially reduces my concern about an assay-specific artifact, although shared mapping or sequence-dependent biases remain possible.

**Biological replication is more limited.** Both adult assays use the same 24 mice, organized into four pools per genotype. You have four matched adult pool comparisons, including both female pairs. The assays do not double that sample size. Nor do hundreds of thousands of CpGs provide hundreds of thousands of independent genotype replicates.

The weak agreement at individual CpGs matters too. I'd trust the aggregate sequence association considerably more than a claim that a particular cytosine reproducibly changes strand preference.

The independent granule-cell atlas and whole-cerebellum datasets strengthen the evidence that the underlying normal phenomenon exists. They don't independently replicate the Bap1 genotype effect.

## 8. What would actually discriminate between mechanisms?

I'd prioritize these comparisons in roughly this order.

| Test | Discriminating prediction |
|---|---|
| **Discordant DNMT3A and TET sequence preferences** | If attenuation follows DNMT3A preference after accounting for TET preference, particularly in 5mCG, preferential deposition becomes more compelling. A stronger relationship with TET preference and chemical composition favors altered oxidation. |
| **Match granule-lineage maturation states** | If the genotype difference largely disappears within equivalent developmental states, altered maturation or cellular composition explains much of the bulk phenotype. Persistence supports a cell-intrinsic modification defect. |
| **Add P21** | An early 5mCG divergence followed by 5hmCG divergence supports altered substrate deposition. An early change in hydroxymethylated share preceding total modification changes favors altered oxidation. |
| **Model saturation and baseline modification** | Persistence at comparable intermediate modification levels would weaken the explanation that bounded methylation fractions mechanically compress the slope. |
| **Measure DNMT3A1 occupancy** | Redistribution corresponding to H2AK119ub changes would support recruitment. Occupancy without matching methylation gains would implicate additional constraints on catalysis. |
| **Measure complementary strands together** | Establishes whether the mutant changes the frequency of molecular asymmetry, its orientation, or both. |

For the first analysis, I'd explicitly model both preference scores and their genotype interactions, then examine the subset where their predicted directions oppose each other. I'd also check how much independent information actually remains in the two scores after controlling for their correlation.

One particularly interesting prediction concerns the developmental gain and loss regions. The [initial atlas observation](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797646483827849) had the jointly favored strand modified in approximately 67% of discordant calls at gain sites, versus 43% at loss sites.

That reversal deserves attention. A sequence favored for deposition and oxidation could accumulate modification preferentially when deposition dominates, then preferentially lose modification when oxidation proceeds through demethylation. The same biochemical sequence preferences could generate opposite observed signatures depending on developmental context.

That's a hypothesis I'd genuinely be excited to investigate.

## Where I land

I currently favor **an early disturbance of chromatin regulation that changes how granule neurons acquire their mature DNA modification patterns**, with DNMT3A-mediated deposition likely contributing to the strand phenotype and TET-dependent processing contributing substantially to its eventual chemical composition.

The evidence for relative redistribution of H2AK119ub by P12 and weaker distant Polycomb contacts by P13 makes that chronology plausible. The small P12 strand phenotype followed by a much larger adult phenotype fits a developmental consequence of earlier chromatin disruption. Differences in tissue preparation, measurement age and cellular composition prevent establishing that causal order within individual neurons.

I would put a simple global reduction in TET activity lower on the list. I'd also put a simple model of increased H2AK119ub recruiting more DNMT3A everywhere fairly low. Neither naturally accounts for the full combination of observations.

The thing I'd emphasize to Cole is that you may have uncovered a dimension of the methylation phenotype that conventional DMR analysis largely discards. When you merge complementary CpGs, you preserve their average and remove their directional difference. Your results suggest BAP1 loss affects both quantities, and those effects can move independently.

That's what makes the strand analysis worth pursuing even if the eventual explanation turns out to involve developmental timing rather than a direct BAP1–DNMT3A interaction.