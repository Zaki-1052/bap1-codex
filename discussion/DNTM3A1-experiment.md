I think Jai should do both experiments. But I’d draw a fairly sharp distinction between **establishing that DNMT3A is required for the Bap1 methylation phenotype, establishing where BAP1 normally acts, and establishing that H2AK119ub recruits DNMT3A1 to produce that phenotype.** Those are three different causal questions, and the proposed experiments address the first two much more effectively than the third.

The encouraging thing is that there’s already a published DNMT3A1 mutant that comes surprisingly close to the separation-of-function experiment your review calls for. There’s also a published BAP1 experiment that directly addresses the distinction Jai was making between losing BAP1 and accumulating H2AK119ub.

## 1. What exactly are we trying to distinguish?

I read [Jai’s December 20 message](https://ferguson-lab-hq.slack.com/archives/C09UUA4MBPD/p1797821590302879), the [preceding discussion about separating BAP1 from H2Aub](https://ferguson-lab-hq.slack.com/archives/C09UUA4MBPD/p1797821331488759), his [epitope-tagging proposal](https://ferguson-lab-hq.slack.com/archives/C09UUA4MBPD/p1797821423290529), and your [mechanistic synthesis](https://github.com/Zaki-1052/bap1-codex/blob/main/reviews/synthesis_mechanism/README.md) and [supporting literature evaluation](https://github.com/Zaki-1052/bap1-codex/blob/main/reviews/synthesis_mechanism/evidence.md).

Jai’s actual wording about identifying sites where the two proteins work together is appropriately modest. The potential problem comes when interpreting *why* they work together.

I see at least four plausible causal routes.

```mermaid
flowchart TD
    B["BAP1 loss"] --> U["H2AK119ub accumulation"]
    B --> P["Loss of other BAP1 functions"]
    U --> R["DNMT3A1 ubiquitin recognition"]
    U --> A["Reduced regulatory activity"]
    P --> A
    U --> K["Altered H3K36me2 acquisition"]
    R --> D["DNMT3A occupancy"]
    A --> D
    K --> D
    K --> C["Catalytic permissiveness"]
    D --> M["DNA methylation deposition"]
    C --> M
    M --> Y["Observed 5mC and 5hmC"]
    T["TET oxidation and turnover"] --> Y
```

The arrows represent candidate mechanisms. Several could operate simultaneously, and I’ve left feedback out for readability.

- **Direct recruitment.** Excess H2AK119ub creates additional binding opportunities for DNMT3A1 through its ubiquitin-dependent recruitment region (UDR).
- **Activity-linked targeting.** BAP1 loss reduces transcription or regulatory activity, permitting DNMT3A to occupy regions from which active transcription would otherwise exclude it.
- **Chromatin substrate remodeling.** H2AK119ub changes the acquisition or retention of H3K36me2 or other marks that determine whether recruitment results in productive methylation.
- **Other BAP1 functions.** Losing the protein disrupts interactions or enzymatic functions that influence transcription, chromatin or DNA modification independently of local H2AK119ub accumulation.

There is also the possibility that some apparent 5mC gains reflect altered oxidation or removal of methylated DNA.

The distinction that matters most here is that **an H2AK119ub-dependent phenotype can still be completely independent of DNMT3A1’s ability to recognize ubiquitin.** H2AK119ub could cause transcriptional repression, which subsequently changes DNMT3A targeting.

That makes the causal problem a little more interesting than simply distinguishing H2Aub from BAP1.

## 2. The Bap1–Dnmt3a double mutant

### What it would genuinely establish

Assuming Jai means a full conditional loss of Dnmt3a in the relevant lineage, the informative experiment is the complete four-genotype comparison.

| Genotype | Biological information |
|---|---|
| WT | Normal developmental acquisition |
| Bap1 KO | Effect of losing BAP1 |
| Dnmt3a KO | Baseline dependence on DNMT3A |
| Double KO | Effect of losing BAP1 in the absence of DNMT3A |

The critical comparison is whether the effect of Bap1 deletion changes when DNMT3A is absent.

For a DNA modification measurement \(M\), define

\[
\Delta_B^{WT}=M_{BKO}-M_{WT}
\]

\[
\Delta_B^{DKO}=M_{Double}-M_{DKO}
\]

and the genetic interaction as

\[
I=\Delta_B^{DKO}-\Delta_B^{WT}.
\]

For hypothetical methylation percentages at a Bap1 hypermethylated region,

| Genotype | Modified CG |
|---|---:|
| WT | 40% |
| Bap1 KO | 55% |
| Dnmt3a KO | 20% |
| Double KO | 20% |

the Bap1 effect goes from +15 percentage points to zero. The interaction is −15 points.

That would be compelling evidence that the excess modification depends on DNMT3A in this genetic and developmental context, assuming adequate precision and comparable cell populations.

It would also be an important advance over the evidence you currently have.

Your [external cerebellar Dnmt3a deletion analysis](https://github.com/Zaki-1052/bap1-codex/blob/main/investigations/cerebellar_dnmt/README.md) already found that normally gaining regions lose an average of **34.60 percentage points** of modified CG after Dnmt3a deletion, compared with 3.72 points at stable regions. Both classes of regions where Bap1 loss produces opposing phenotypes are affected.

That tells you DNMT3A is important for *normal acquisition* at those locations. The double mutant would tell you whether DNMT3A is also necessary for the *additional acquisition caused by Bap1 loss*.

Those observations are biologically distinct.

### Why suppression would leave the recruitment mechanism unresolved

Consider these two models.

| | Direct recruitment | Activity-linked targeting |
|---|---|---|
| BAP1 loss | H2AK119ub increases | Regulatory activity decreases |
| Intermediate | DNMT3A1 binds ubiquitinated nucleosomes | DNMT3A gains access to less active chromatin |
| Bap1 KO outcome | Increased methylation | Increased methylation |
| Double KO outcome | Excess disappears | Excess disappears |

The double knockout removes the common downstream enzyme. Both routes predict suppression.

And the activity-linked explanation has real experimental support. Stroud et al. showed that inducing early neuronal transcription reduced DNMT3A occupancy across activated genes, with repeated early activation producing modest reductions in adult gene-body mCA. Their genetic perturbation of a transcriptional repressor supported the same general relationship. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC5693680/?utm_source=chatgpt.com)

The extrapolation to your data is that reduced activity could permit additional methylation. That reverse direction, particularly at distal cerebellar enhancers and for CG methylation, remains a hypothesis.

There's also a subtler limitation. If Bap1 loss normally reduces TET-mediated oxidation, eliminating DNMT3A could remove much of the methylated substrate on which that effect depends. The resulting suppression could occur without Bap1 loss ever increasing DNMT3A recruitment.

### The floor problem is especially important in your project

Imagine modified CAC at a locus.

| Genotype | Modified CAC |
|---|---:|
| WT | 3.0% |
| Bap1 KO | 4.5% |
| Dnmt3a KO | 0.1% |
| Double KO | 0.1% |

That is a strong interaction statistically. Mechanistically, it tells you very little about selective targeting because the knockout has essentially eliminated the process you're trying to modulate.

This is especially relevant for neuronal non-CG methylation. It also matters for CG at sites undergoing extensive postnatal acquisition.

I'd explicitly distinguish sites retaining substantial modification in the Dnmt3a single mutant from sites where the biological process has effectively disappeared. A statistically significant interaction at the former is generally more informative about selective dependence.

The converse also matters. A nonsignificant residual Bap1 effect is insufficient to establish suppression. You'd want an interaction estimate and a sufficiently narrow interval around the residual effect.

### Where I think the double mutant becomes particularly interesting

I would measure the chromatin phenotype in the double mutant too.

| Result | Interpretation |
|---|---|
| H2AK119ub remains elevated, methylation excess disappears | DNMT3A is required for the excess downstream of, or parallel to, the persistent ubiquitin phenotype. |
| H2AK119ub and H3K27ac loss persist, methylation excess disappears | The upstream chromatin changes can be maintained without the excess DNA modification. Both recruitment and activity-linked targeting remain viable. |
| H2AK119ub persists, but H3K27ac recovers alongside loss of excess methylation | DNA methylation may help maintain regulatory repression. Developmental feedback becomes more plausible. |
| H2AK119ub redistribution itself changes substantially | The assumed one-way pathway is incomplete. DNMT3A loss may influence Polycomb distribution or cell state. |
| Methylation excess persists with verified Dnmt3a deletion | An exclusively DNMT3A-dependent explanation fails at those sites. Other writers, oxidation, maintenance and pre-existing modification become relevant. |

These are genuine mechanistic gains. In particular, the double mutant might tell you whether the H3K27ac phenotype is upstream or downstream of DNA methylation, which is itself a worthwhile question.

## 3. BAP1 epitope tagging

I actually think the most directly relevant precedent for Jai’s tagging proposal is **Conway et al., 2021**.

They encountered essentially the same problem Jai described. Commercially available ChIP-grade BAP1 antibodies were inadequate, so they expressed FLAG/HA-tagged BAP1 in mouse ESCs and performed anti-HA ChIP-seq.

They identified 2,291 BAP1 target genes, found poor overlap between BAP1 and PRC1/PRC2 occupancy, and nevertheless observed widespread H2AK119ub accumulation after BAP1 loss. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC8428331/?utm_source=chatgpt.com)

That combination is extremely relevant to your interpretation.

**The genomic distribution of a deubiquitinase need not coincide with the genomic distribution of the substrate that accumulates after its removal.**

BAP1 may transiently remove ubiquitin across extensive chromatin territories while showing stable, assay-detectable enrichment at a more restricted set of loci. Loss of BAP1 can also redistribute other chromatin regulators, producing effects at sites it rarely occupies.

### What a BAP1 map would let you ask

I'd compare developmental BAP1 occupancy against independently defined categories of loci.

| Observation in WT | What it would suggest |
|---|---|
| BAP1 enrichment at future H2AK119ub-gain/5mC-gain sites | Local BAP1 action is plausible at those sites. |
| BAP1 enrichment preferentially at future H3K27ac-loss sites | A role in maintaining transcriptionally permissive chromatin deserves particular attention. |
| BAP1 enrichment at future focal methylation deficits | BAP1 may participate locally in normal developmental transitions at these elements. |
| Little detectable BAP1 at most affected sites | Diffuse enzymatic surveillance, transient occupancy and indirect redistribution remain viable. |

There is a useful comparison beyond simple overlap. Does early BAP1 occupancy predict the subsequent mutant phenotype **among regions with comparable initial accessibility, transcriptional activity, H2AK119ub, H3K36me2 and DNA modification?**

Otherwise, enrichment at future affected elements could simply reflect BAP1's preference for active chromatin.

I'd favor an endogenous tag for this purpose, with evidence that the tagged allele retains normal abundance, localization, complex function and H2AK119ub regulation. Conway’s approach demonstrates feasibility, although their ectopic expression is a limitation for quantitative interpretation.

### What the tag cannot establish

Even if the BAP1 peaks line up beautifully with every H2AK119ub-gain/5mC-gain site, you still haven't independently varied BAP1 and H2AK119ub.

The same spatial correspondence could arise because BAP1 normally:

- Removes H2AK119ub locally.
- Maintains transcription through a chromatin-associated complex.
- Regulates another substrate.
- Performs several of these functions together.

Nor does BAP1 occupancy establish DNMT3A1 occupancy.

If the central manuscript claim eventually becomes direct DNMT3A1 recruitment, **a developmental DNMT3A1 occupancy map is the more direct missing measurement.** The BAP1 map answers an equally legitimate but different question about where the original perturbation acts.

## 4. The strongest separation-of-function experiment already has a published starting point

Your review correctly identifies selective disruption of ubiquitin recognition as the decisive genetic comparison.

The best candidate I found is the ubiquitin-contact mutant from **Gretarsson et al., Science Advances, 2024**.

They distinguished two components of the DNMT3A1 UDR interaction with ubiquitinated nucleosomes.

- The nucleosome acidic-patch interaction, disrupted by R181E.
- The ubiquitin interaction, disrupted by the substitution they designate **DNMT3A1 Ub mut**, \(^{206}\mathrm{WLARW}^{210}\rightarrow\mathrm{AAARA}\), using their numbering.

The distinction matters because the two mutants behaved differently.

In reconstituted mouse ESCs lacking the endogenous DNMT machinery, the ubiquitin-contact mutant showed reduced localization at Polycomb-associated CpG islands while its localization and methylation activity retained positive relationships with H3K36me2. R181E showed broader impairment in the absence of DNMT3L.

They also showed that adding the ubiquitin-contact mutation partially reversed aberrant Polycomb-associated hypermethylation caused by the W330R PWWP mutation in mouse mesenchymal cells. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC11352909/?utm_source=chatgpt.com)

That is remarkably close to the experimental logic you need.

There are important differences. Their hypermethylation experiment started with an abnormal PWWP domain, was performed in a different cellular context, and concerned Polycomb-associated promoters. Your proposed mechanism concerns excess ubiquitin acting on otherwise normal DNMT3A1 in developing neurons.

Consequently, this is a **published candidate separation-of-function allele**, with encouraging evidence of selectivity. Its selectivity in cerebellum remains to be demonstrated.

### The decisive comparison

Replace the full Dnmt3a knockout in the factorial design with selective impairment of DNMT3A1 ubiquitin recognition.

| | Normal DNMT3A1 | Ub-recognition-impaired DNMT3A1 |
|---|---|---|
| Normal BAP1 | Reference | Basal effect of losing ubiquitin recognition |
| Bap1 KO | Existing phenotype | Test of ubiquitin-dependent recruitment |

The important quantity becomes

\[
I_{\mathrm{Ub}} =
(M_{BKO,Ubmut}-M_{WT,Ubmut})
-
(M_{BKO,WT}-M_{WT,WT}).
\]

The analogous interaction should also be estimated for **DNMT3A1 occupancy during methylation acquisition**.

If both occupancy and subsequent methylation excess are selectively attenuated, while H2AK119ub accumulation, activity changes and general methyltransferase competence remain comparable, you have a substantially stronger argument for direct ubiquitin-dependent recruitment.

An endogenous allele would be the strongest implementation. A matched WT-versus-mutant complementation comparison in an appropriate neuronal model could establish whether the proposed allele is sufficiently selective before committing to another mouse line.

### Why the obvious alternative alleles are weaker

| Perturbation | What it tests | My assessment |
|---|---|---|
| Full Dnmt3a KO | Dependence on the enzyme | Valuable first experiment |
| Dnmt3a1-specific KO | Dependence on the long isoform | More specific, still removes numerous functions |
| DNMT3A1 Δ22–209 | Dependence on most of the unique N-terminus | Too broad for a ubiquitin-specific conclusion |
| R181E | Nucleosome acidic-patch engagement | Broader impairment complicates interpretation |
| W330R | PWWP-dependent targeting and regulation | Useful mechanistic comparator, poor selective test |
| Ub-contact mutant | Contribution of ubiquitin recognition | Best existing candidate for the recruitment question |

Gu et al. established that DNMT3A1 has a major role in postnatal development and that its N-terminal region participates in H2AK119ub recognition. Their genetic evidence strongly motivates an isoform-specific investigation. The large deletion still removes many possible interactions simultaneously. [pubmed.ncbi.nlm.nih.gov](https://pubmed.ncbi.nlm.nih.gov/35534561/?utm_source=chatgpt.com)

Wapenaar et al. further demonstrated that the UDR participates in multivalent nucleosome engagement, including stabilization of interactions involving H3K36me2. This is precisely why assuming that any UDR mutation is ubiquitin-specific would be dangerous. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC11624362/?utm_source=chatgpt.com)

For the Ub-contact mutant, I'd require evidence of preserved protein abundance, nuclear localization, basal catalytic competence, H3K36me2-associated targeting and sufficient residual developmental methylation. I'd also want a positive control demonstrating that ubiquitin-dependent recruitment actually has been impaired in the relevant cells.

## 5. Separating BAP1 itself from H2AK119ub requires a different experiment

This is the question Jai raised immediately before suggesting tagging.

There are two complementary genetic approaches with good primary-literature precedents.

### A. Catalytically inactive BAP1

Conway et al. compared Bap1-null cells complemented with WT BAP1 or the catalytically inactive **C91S** mutant.

WT BAP1 restored H2AK119ub regulation. C91S failed to do so, and much of the transcriptional phenotype resembled the BAP1 knockout. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC8428331/?utm_source=chatgpt.com)

Applied to your system, assuming comparable expression, complex assembly and localization:

| Result | Implication |
|---|---|
| WT rescues, C91S does not | BAP1 catalytic activity is required for the phenotype under study. |
| Both rescue DNA methylation despite persistent H2AK119ub elevation with C91S | Strong evidence for a noncatalytic contribution to DNA regulation. |
| C91S gives partial rescue | Catalytic and noncatalytic contributions become plausible, subject to mutant validation. |

The limitation is that C91S disables BAP1's catalytic activity across substrates. It cannot uniquely assign a phenotype to H2AK119ub. Catalytically inactive proteins can also retain or acquire abnormal substrate interactions.

Still, this would be a meaningful way to separate the physical presence of BAP1 from its enzymatic activity.

### B. Prevent H2AK119ub accumulation while BAP1 remains absent

This is the experiment I find most compelling for Jai's original BAP1-versus-H2Aub question.

**Fursova et al., 2021** conditionally removed BAP1 in mouse ESCs while independently disrupting PRC1 catalytic activity. They found that blocking PRC1 catalysis reversed the widespread transcriptional reductions associated with BAP1 removal. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC8091973/?utm_source=chatgpt.com)

That is a direct experimental precedent for the causal logic the lab needs.

The analogous question would be whether preventing the excess H2AK119ub deposition suppresses the DNA phenotype while BAP1 remains absent.

There's a reason to favor catalytic perturbation over simply deleting a PRC1 component. RING1B catalytic mutants can separate H2A ubiquitination from aspects of PRC1 complex integrity, although loss of the mark itself still perturbs PRC2 and canonical PRC1 recruitment. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC7033561/?utm_source=chatgpt.com)

The practical complication is that eliminating PRC1 catalysis is a large perturbation of neuronal development and chromatin regulation. Removing essentially all H2AK119ub could produce a radically different developmental state. A comparison that corrects the excess toward physiological levels would be easier to interpret if achievable.

And importantly, even a convincing rescue would support **H2AK119ub dependence** without resolving whether DNMT3A directly reads the mark. Both direct recruitment and H2AK119ub-mediated transcriptional suppression could be rescued.

That is why the PRC1 and DNMT3A1 separation experiments are complementary.

## 6. The predictions I would actually register

The most useful analysis would classify loci beforehand using your existing data, then test these predictions in independent biological material.

| Observation after Bap1 loss | Direct ubiquitin recruitment | Activity-linked targeting | Altered substrate permissiveness |
|---|---|---|---|
| H2AK119ub gain with little early activity change | DNMT3A1 occupancy can increase | Little additional occupancy expected from activity alone | DNA outcome depends on substrate state |
| Activity loss without substantial local H2AK119ub gain | Weak prediction of additional recruitment | Increased targeting is plausible | Depends on accompanying chromatin changes |
| Ub-contact mutant introduced | Occupancy and methylation excess attenuate | Excess persists if activity loss persists | May persist if substrate changes dominate |
| DNMT3A1 occupancy increases but DNA modification falls | Recruitment occurs but cannot explain the outcome alone | Targeting alone is insufficient | Strongly compatible |
| H3K36me2 acquisition deficit precedes DNA deficit | Requires an additional mechanism | Could reflect an upstream transcriptional change | Supports the proposed substrate mechanism |
| Early activity loss precedes occupancy gain, which survives Ub-contact mutation | Weakens direct recruitment as the main explanation | Strong support | Compatible with a coupled mechanism |

Here, activity should encompass relevant transcriptional and regulatory measurements. H3K27ac is informative, but a reduction in acetylation alone cannot establish transcription-dependent exclusion of DNMT3A.

I'd also keep the DNA measurements chemically explicit.

\[
T=5mCG+5hmCG
\]

A 5mCG increase with an approximately compensating 5hmCG decrease and little change in \(T\) is a substantially different phenotype from increased \(T\). The former is compatible with altered oxidation. The latter establishes net accumulation of modified CG, while still leaving deposition rate versus removal unresolved.

### Your opposite-direction phenotype may be the best discriminator

This is where I think the existing review has a particularly strong idea.

At the focal RING1B-gain regions, your review reports an average mutant–control difference in total modified CG of +0.60 percentage points at P12 and −13.67 points in adults. Those regions acquire focal accessibility and H3K4me3 increases, and the early H3K27me3 difference appears more regional than focal.

Meanwhile, the acetylation-loss group shows excess acquisition.

What if DNMT3A1 occupancy actually increases at **both** classes?

That would reconcile a genuine ubiquitin-recruitment mechanism with the apparently contradictory DNA phenotypes. The enzyme arrives, but whether it methylates nearby DNA depends on the substrate.

This is supported by two complementary biochemical observations.

- Wapenaar et al. found that H2AK119ub promotes DNMT3A1 complex engagement, while the presence of H3K36me2 substantially affects productive methylation. [pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC11624362/?utm_source=chatgpt.com)
- McDonald et al. found that full-length DNMT3A1 displayed enhanced UDR-dependent binding to H2AK119ub nucleosomes without preferentially methylating them when offered an unmodified competitor. [pubmed.ncbi.nlm.nih.gov](https://pubmed.ncbi.nlm.nih.gov/43152174/?utm_source=chatgpt.com)

These results make an occupancy–methylation dissociation an experimentally grounded possibility.

Your current H3K36me2 analysis also argues for restraint. The interaction with H3K36me2 **level** is interesting, but the corresponding interaction with **change** is nearly absent, and extensive matching substantially weakens the modified-CAC result. The acquisition mechanism remains open.

I'd therefore make a fairly specific prediction.

> If H2AK119ub recruits DNMT3A1 broadly but local chromatin determines productive methylation, selective disruption of ubiquitin recognition should reduce the occupancy gain in both classes, while preferentially reducing the DNA methylation excess in the permissive class.

That would be a particularly informative outcome because it explains both directions through a common recruitment event and a divergent downstream response.

## 7. What I would prioritize for the lab

Given that Jai is already planning the double mutants, I'd keep that experiment and organize the subsequent work around the strength of the claim each result permits.

| Experiment | Strongest defensible conclusion |
|---|---|
| BAP1 epitope tagging | Where BAP1 normally associates with chromatin |
| Bap1 × Dnmt3a double mutant | Which Bap1-dependent DNA phenotypes require DNMT3A |
| Developmental DNMT3A1 occupancy | Whether DNMT3A1 redistributes before the DNA phenotype |
| WT versus catalytic-dead BAP1 | Whether BAP1 catalytic activity is required |
| Bap1 loss × PRC1 catalytic impairment | Whether the phenotype requires PRC1-dependent ubiquitination |
| Bap1 loss × DNMT3A1 Ub-contact mutant | Whether DNMT3A1 ubiquitin recognition contributes to the phenotype |

For the experiments already being discussed, the highest-value addition would be measuring DNMT3A1 occupancy during acquisition alongside chromatin and resolved DNA modifications, with particular attention to lineage, recombination timing, cell composition and quantitative chromatin normalization. Adult endpoints alone will have difficulty separating initial targeting from feedback.

For the next mechanistic investment, I'd prioritize the **DNMT3A1 Ub-contact mutant** if the question is why methylation increases, and **PRC1 catalytic epistasis** if the question is whether H2AK119ub accumulation mediates the effects of BAP1 loss. Both have stronger experimental precedents than I initially expected.

My overall judgment is that Jai’s double mutant is worth doing even if the selective allele eventually becomes available. The complete knockout establishes the extent of DNMT3A dependence against which a selective mutant can be interpreted.

And the most interesting possible outcome might be **complete suppression with the full knockout but only partial suppression with the ubiquitin-contact mutant**, provided the latter is demonstrably functional and selective. That would give the lab a concrete reason to investigate how much of the phenotype arises through ubiquitin recognition and how much through other DNMT3A-dependent processes.

It would also move the project beyond asking which single mechanism is correct. Your two classes of developmental methylation changes already give you a biological reason to suspect that more than one is operating.