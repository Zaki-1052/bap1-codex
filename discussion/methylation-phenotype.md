I think the most compelling model is that **BAP1 loss disrupts how granule neurons establish their mature DNA methylation landscape through several intersecting mechanisms.** Changes in DNMT3A1 targeting, local chromatin permissiveness, transcriptional activity and TET-mediated oxidation could all contribute, with their relative importance varying across the genome.

I made two complementary figures. The first is the mechanistic model I'd put up at lab meeting. The second is a more detailed scientific figure that connects that model to the actual measurements.

## 1. The integrated working model

![Mechanistic working model of the BAP1 methylation phenotype](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-working-model.png)

[**Vector PDF**](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-working-model.pdf) · [4K PNG](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-working-model.png) · [Editable SVG](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-working-model.svg)

I drew the direct recruitment and transcription-dependent hypotheses as converging pathways because I think there's a genuine possibility that **both are operating in the same genomic regions**. A change in ubiquitination could increase the probability of DNMT3A1 binding while a change in regulatory activity determines whether the enzyme can productively methylate nearby DNA.

The purple dashed arrows represent proposed biological mechanisms. The solid arrows represent established biochemical reactions.

## 2. The detailed mechanistic figure

![Detailed BAP1 methylation schematic showing chromatin targeting, cytosine chemistry, regional correlations and developmental measurements](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-methylation.png)

[**Vector PDF**](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-methylation.pdf) · [High-resolution PNG](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-methylation.png) · [Editable SVG](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/BAP1-methylation.svg)

This is the one I'd spend more time with. I designed it to work at multiple levels, from the molecular interactions at a nucleosome through the chemistry of individual cytosines to the genomic patterns in your data.

## What I think is happening biologically

Three observations particularly influenced how I constructed these figures.

### DNMT3A1 recruitment and methylation can come apart

I took Cole's original recruitment hypothesis seriously. The biochemical evidence for DNMT3A1 recognizing H2AK119ub is convincing. But the more recent substrate competition experiments make the distinction between binding and catalysis particularly interesting.

H2AK119ub could facilitate docking through the DNMT3A1 ubiquitin-dependent recruitment region. H3K36me2 recognition through PWWP could favor productive methylation. H3K4me3 and persistent transcription factor occupancy could oppose it.

Your matched regulatory regions are a beautiful example of why this matters.

| Adult mutant − control | H3K4me3 and RING1B gain | H3K27ac loss |
|---|---:|---:|
| H2AK119ub (log₂) | +0.754 | +0.754 |
| 5mCG at center | −5.26 pp | +8.75 pp |
| 5hmCG at center | −2.24 pp | −1.46 pp |
| **Total modified CG at center** | **−7.52 pp** | **+7.29 pp** |
| Total modified CG 3–12.5 kb away | +1.24 pp | +2.88 pp |

These groups were deliberately matched on their relative ubiquitin increase and normal DNA modification levels.

I keep coming back to the possibility that DNMT3A1 occupancy increases at **both** classes of sites, yet only one becomes productively methylated. That would reconcile an important part of Cole's model with the apparently contradictory methylation phenotype. The reverse causal direction remains plausible, too. Persistent unmethylated CpGs could help recruit the chromatin machinery we observe at the deficit sites.

[Matched-region results](/Users/zakiralibhai/codex-research/research/investigations/discordance/cores.md) · [Chromatin context](/Users/zakiralibhai/codex-research/research/investigations/discordance/context.md) · [Biochemical evidence](/Users/zakiralibhai/codex-research/research/reviews/synthesis_mechanism/evidence.md)

### The TET hypothesis is more interesting when you include iterative oxidation

I deliberately drew the complete oxidation pathway through 5fC and 5caC, including their routes back to unmodified cytosine.

This is important because TET enzymes participate in both the **production and consumption of 5hmC**.

A reduction in iterative oxidation could simultaneously leave behind more 5mC, produce less new 5hmC and preserve some existing 5hmC that would otherwise undergo further oxidation. Increased methylation deposition could operate alongside this process.

And look at what happens in the most highly acetylated positions within your 584 highly acetylated genes.

| 5mCG | P12 | Adult | Developmental change |
|---|---:|---:|---:|
| Control | 53.77% | 34.74% | −19.03 pp |
| Mutant | 53.70% | 40.14% | −13.56 pp |

**The adult methylation excess emerges while both groups are losing 5mCG.**

That observation fundamentally changes the mechanistic question for me. How much of the excess reflects additional methylation being deposited, and how much reflects methylation that would ordinarily have disappeared during maturation?

I would keep both mechanisms alive. The adult *Tet1–3* RNA measurements give little support to a generalized transcriptional decrease, while leaving changes in TET recruitment, accessibility and catalytic activity open.

[Developmental comparison](/Users/zakiralibhai/codex-research/research/discussion/5hmc-k27ac.md) · [Underlying pool measurements](/Users/zakiralibhai/codex-research/research/investigations/gene_contacts/results/fifth_samples.tsv.gz) · [Tet expression analysis](/Users/zakiralibhai/codex-research/research/investigations/rna/REPORT.md)

### The amount of modification and its chemical composition have different spatial patterns

This is where I think Astra's and Fable's interpretations really complement each other.

Across 86,553 adult genomic regions of 25 kb, the correlations are striking.

| Change in | Total modified CG | 5hmCG share |
|---|---:|---:|
| H2AK119ub rank | **+0.423** | −0.055 |
| Protected CAC | **+0.541** | +0.201 |
| Hi-C compartment score | +0.083 | **+0.438** |

I think the regional relationship between ubiquitination, CAC and total modified CG makes a shared influence on DNA methylation deposition particularly plausible. Meanwhile, the hydroxymethylated share appears much more closely coupled to the developmental and transcriptional organization of the genome.

These patterns can coexist within the same gene. They also explain why averaging across a gene body can obscure a substantial local methylation phenotype.

I kept MeCP2-GST and genome folding as supporting evidence in the accompanying explanation. Establishing an endogenous MeCP2-dependent feedback mechanism or a causal role for compartment changes would require evidence beyond what the current assays provide.

[Regional analysis](/Users/zakiralibhai/codex-research/research/investigations/discordance/regional.md) · [Actual correlation table](/Users/zakiralibhai/codex-research/research/investigations/discordance/results/map_rho.tsv) · [CAC and MeCP2-GST](/Users/zakiralibhai/codex-research/research/discussion/cac.md)

---

## The evidence behind the drawings

I wrote an accompanying [**figure guide and mechanistic interpretation**](/Users/zakiralibhai/codex-research/research/discussion/methylation-model/README.md) with the evidence for each panel, competing explanations, experimental limitations and what would distinguish the proposed mechanisms. It's linked from the discussion index.

Both figures are original vector illustrations, including the nucleosomes, protein domains, DNA, chemical structures and quantitative plots. I checked the rendered PDFs, verified the plotted values against the existing result tables, and confirmed all 38 local evidence and figure paths in the guide. I didn't rerun the scientific analyses.

The protein arrangements are conceptual illustrations of possible molecular interactions. The available bulk measurements cannot establish that those interactions occur on the same nucleosome or within the same neuron. I also preserved the distinction between the four measured DNA pools per genotype per age and the much larger number of genomic observations.

**My strongest biological prediction is that the relationship between DNMT3A1 occupancy and productive methylation will differ between the regulatory centers that remain accessible and those that lose acetylation.** Measuring that distinction during maturation would tell us a great deal about how these theories fit together.
