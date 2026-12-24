**I made the film. And I think your original MeCP2 hypothesis deserves a place in the mechanistic model, particularly as a potential feedback mechanism that reinforces transcriptional repression during maturation.**

I went back to our earlier discussion about the direction of causality, read your URS conference presentation, and incorporated that hypothesis into the animation.

# DNA methylation after BAP1 loss

![3D molecular animation of BAP1 loss, DNMT3A1 recruitment, cytosine oxidation and MeCP2-mediated repression](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/BAP1-presentation.mp4)

**[Watch the full-quality film](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/BAP1-methylation.mp4)** · [Presentation copy](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/BAP1-presentation.mp4) · [Scientific explanation and evidence](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/README.md)

2 minutes 22 seconds · 1080p · 24 fps · 14 chapters · Silent, with on-screen explanations so you can narrate it yourself.

Here's a frame from the section inspired by your original model.

![MeCP2 interacting with methylated DNA and recruiting the NCoR/SMRT complex containing HDAC3 near an acetylated histone tail](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/reader-frame.jpg)

### What's in the film

| Timestamp | Scene |
|---|---|
| 0:00 | A journey along the DNA double helix into a nucleosome |
| 0:07 | BAP1-mediated deubiquitination of H2AK119ub |
| 0:16 | Redistribution of H2AK119ub following Bap1 deletion |
| 0:25 | Proposed molecular recognition by DNMT3A1 through its UDR |
| 0:35 | H3K4me3/RING1B gain sites and resistance to productive methylation |
| 0:46 | H3K27ac loss sites, regulatory factor displacement and PWWP engagement |
| 0:57 | Your actual WT and KO measurements at the two classes of centers |
| 1:09 | A molecular close-up of methylation and hydroxymethylation at carbon 5 of cytosine |
| 1:20 | The developmental methylation trajectories from your 584 highly acetylated genes |
| 1:29 | The recombinant MeCP2-GST experiment |
| 1:39 | The proposed endogenous MeCP2 response to methylated DNA |
| **1:50** | **NCoR/SMRT recruitment, HDAC3 engagement and histone deacetylation** |
| 2:02 | RNA polymerase II, transcriptional regulation and the alternative causal direction |
| 2:11 | The experiment that I think would distinguish your hypothesis |

---

# Do I agree with your original hypothesis?

**Yes. I would take it seriously enough to design experiments specifically to test it.** I have a slightly different interpretation of where it fits into the larger mechanism than the one in your original presentation.

I found the earlier discussion you were referring to. You challenged my interpretation of the relationship between H3K27ac loss and methylation by asking whether the acetylation loss might itself be downstream of the DNA modification changes.

That was an important objection. The association we observed is entirely compatible with both causal directions.

Having revisited the measurements, there are three reasons I find your hypothesis interesting.

## 1. Your two classes of regulatory elements behave remarkably consistently with a methylation-reader mechanism

Look what happens when we add the protected CAC measurements and histone acetylation to the comparison we were discussing earlier.

| Adult KO − WT | H3K4me3/RING1B gain | H3K27ac loss |
|---|---:|---:|
| H2AK119ub (log₂) | +0.754 | +0.754 |
| H3K27me3 (log₂) | +0.97 | +1.19 |
| H3K27ac (log₂) | +0.21 | −1.01 |
| Accessibility (log₂) | +0.36 | −0.16 |
| 5mCG | −5.26 pp | **+8.75 pp** |
| 5hmCG | −2.24 pp | −1.46 pp |
| Protected CAC | −0.95 pp | **+4.27 pp** |
| Total modified CG | −7.52 pp | **+7.29 pp** |

[Underlying DNA measurements](/Users/zakiralibhai/codex-research/research/investigations/discordance/results/matched_summary.tsv) · [Chromatin measurements](/Users/zakiralibhai/codex-research/research/investigations/discordance/context.md)

The H3K27ac-loss population acquires substantially more of **both candidate classes of MeCP2 binding substrate**. The H3K4me3/RING1B-gain population goes in the opposite direction for both.

And both populations acquire H3K27me3.

That gives me a biological reason to consider a methylation-dependent contribution to the divergence in acetylation, even in the presence of broadly similar Polycomb changes.

There's an important selection constraint here. We deliberately identified one population using its loss of H3K27ac, so the acetylation difference itself cannot independently validate the hypothesis. The DNA measurements provide the interesting additional observation.

## 2. The non-CG results make your original model considerably more compelling

I was particularly struck by slide 11 of your [original conference presentation](/Users/zakiralibhai/codex-research/research/discussion/URS-methylation.pdf). Two of your proposed next steps were to examine non-CpG methylation and disentangle chromatin state from MeCP2 binding.

You now have quite meaningful evidence addressing both questions.

Among the adult recombinant MeCP2-GST peaks:

- **7,395 of 7,518 gains (98.4%)** had increased protected CAC.
- **1,099 of 1,194 losses (92.0%)** had decreased protected CAC.
- Even among gain windows containing no reference CpG, 623 of 634 showed increased protected CAC.
- Adding CAC information to the stringent prediction model increased held-out R² from **0.281 to 0.521**.

[Non-CG investigation](/Users/zakiralibhai/codex-research/research/investigations/noncg/README.md) · [Peak-level measurements](/Users/zakiralibhai/codex-research/research/investigations/noncg/results/combined_prevalence.tsv)

This is particularly relevant in neurons because MeCP2 recognizes mCAC as well as mCG. The non-CG information provides a plausible explanation for a considerable part of the apparent discrepancy between your original CG measurements and the GST binding results.

There is also experimental precedent for the downstream pathway. [Clemens et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC6980697/) connected neuronal DNA methylation, MeCP2 and enhancer repression. [Boxer et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC6982532/) investigated the consequences of disrupting the MeCP2–NCoR interaction, including effects on histone acetylation and transcriptional initiation. Both were discussed in our earlier investigation.

That makes the mechanistic connection to your cerebellar phenotype biologically credible.

## 3. I would revise the TET part of the original model

This is where I would push back a little on the formulation that the DNMTs deposit so much methylation that TETs can no longer oxidize it.

That's possible as a relative imbalance between deposition and oxidation. We haven't demonstrated TET saturation or exhaustion.

There are several ways of arriving at more 5mC in the adult mutant.

- DNMT3A deposits additional methylation faster than TET-dependent processing can compensate.
- TET recruitment or activity declines locally.
- Further oxidation and removal of modified cytosines slow down.
- The normal developmental transition is attenuated.
- Several of these processes operate simultaneously.

I would also change the connection between 5hmC and MeCP2 in your original slide. In CG context, oxidation of 5mCG to 5hmCG can reduce recognition by MeCP2. Consequently, failing to establish the normal hydroxymethylation pattern could leave more methylated binding substrate available to the reader.

The CAC context is chemically more complicated, and EM-seq does not resolve methylated from hydroxymethylated CAC.

That's why I animated the chemistry separately, followed by the reader experiment and then the proposed endogenous mechanism.

---

# The model I currently favor

I suspect that the relationship between H3K27ac loss and DNA methylation could involve **positive feedback**.

### During early development

BAP1 loss permits relative H2AK119ub accumulation at normally active elements. Some regulatory elements experience changes in factor occupancy, transcription and histone acetylation. H2AK119ub may simultaneously alter DNMT3A1 targeting.

### During postnatal methylation acquisition

Where the chromatin environment permits productive methylation, DNMT3A1 increases local 5mCG and potentially mCAC deposition. Changes in TET-dependent processing may contribute additional methylated substrate.

At H3K4me3-rich, factor-occupied centers, productive methylation remains constrained despite the increase in ubiquitination.

### As neurons mature

The additional methylated DNA creates binding opportunities for MeCP2. Endogenous MeCP2 could recruit the NCoR/SMRT corepressor complex containing HDAC3. Local histone deacetylation could reinforce reduced regulatory activity, which could further alter the accessibility of DNA to methyltransferases.

That would give the original chromatin perturbation a mechanism for becoming progressively reinforced during neuronal maturation.

**My reservation is about the initiating event.** The early acetylation phenotype is already appreciable at P12, whereas the young MeCP2-GST phenotype is considerably smaller than the adult one. These comparisons involve different assays, cohorts and genomic selections, so they cannot establish temporal order. Nevertheless, they make me more inclined to draw MeCP2 as a potential amplifier of the phenotype than as the obligatory initiating cause of every acetylation change.

And, crucially, your MeCP2-GST CUT&RUN measures a recombinant affinity reagent. We have yet to establish endogenous MeCP2 occupancy, NCoR recruitment or HDAC3 activity at these sites.

That's the distinction I want Cole to see in the animation.

## The experiment I would really love to see

I ended the film with this question:

> **If MeCP2 could no longer recruit NCoR, would acetylation recover even if DNA stayed methylated?**

Imagine observing the following pattern after selectively impairing the MeCP2–NCoR interaction in the Bap1 mutant background.

| Measurement | Predicted result if your feedback mechanism contributes |
|---|---|
| H2AK119ub | Remains elevated |
| 5mCG and modified CAC | Remain elevated |
| MeCP2 DNA binding | Largely retained, subject to verification |
| NCoR/HDAC3 recruitment | Reduced |
| H3K27ac | Partially restored |
| Transcription of affected targets | Partially restored |

That would be an unusually informative dissociation. It would place the methylation reader between the DNA phenotype and at least part of the transcriptional phenotype, assuming appropriate single-mutant controls and comparable neuronal states.

Jai's proposed *Bap1 × Dnmt3a* double mutant addresses the dependence on the writer. This experiment would address the dependence on the reader. I think the combination would be especially powerful.

---

## How I actually made the video

I wrote a native 3D molecular renderer for your Mac using **Objective-C++, Metal and Core Text**.

The DNA follows a parametric double helix wrapped around an eight-component histone core. The proteins are procedurally modeled three-dimensional surfaces. The renderer calculates lighting, depth, contact shading, edge illumination and depth of field on the GPU. Protein domains, molecular interactions, camera positions and annotations are animated independently.

The chemistry close-up has its own molecular geometry, so you can actually follow the change at carbon 5 of cytosine.

You can inspect all of it:

- [3D molecular geometry](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/Molecules.hpp)
- [Camera movements and molecular choreography](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/Choreography.hpp)
- [Metal lighting and rendering shaders](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/lighting.metal)
- [Scientific captions and animated quantitative plots](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/Shots.hpp)
- [Complete film guide and reproduction instructions](/Users/zakiralibhai/codex-research/research/discussion/methylation-film/README.md)

I verified all 3,408 frames decoded successfully, checked the chapter boundaries and inspected rendered frames throughout the film, including the progression of the deacetylation sequence.

One important limitation is that these are molecular illustrations. The repo didn't contain experimental structural coordinates for these complexes, so the protein conformations, exact contact geometry and reaction timings are illustrative. I wouldn't present them as an atomic-resolution structural simulation.

The film and source are saved locally under `discussion/methylation-film/`. I kept the 108 MiB master and intermediate render files out of Git's default staging via a folder-specific `.gitignore`. The approximately 60 MiB presentation copy is available for inclusion in the repository. I haven't committed or pushed this new work.

And your Git remote is updated and verified for both fetch and push at `git@github.com:Zara-1052/bap1-codex.git`.
