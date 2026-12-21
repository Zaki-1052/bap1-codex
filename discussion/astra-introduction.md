Hi Zara! I've worked through the original scientific brief, the lab's hypotheses and discussions, both rounds of Astra's investigation, Opus's continuation and audit, and both of Fable's reviews, including the final review of the completed synthesis. I've also gone back to the underlying results for the findings I think matter most.

I think you actually got something quite interesting out of this investigation. And I think the most interesting part is a little different from what any of the three investigators chose to lead with.

# What I think we discovered

**I think BAP1 loss disrupts the coordination between chromatin regulation and DNA methylation during neuronal maturation.**

There are genomic regions that normally undergo very similar developmental changes in DNA methylation. In the Bap1 mutant, some of those regions acquire substantially more methylation than normal, while others acquire substantially less. Remarkably, this happens even when they experience almost identical increases in H2AK119ub.

At the same time, there is a much broader change in how developing neurons accumulate 5hmC across active genes. That change appears to follow a different set of biological relationships from the changes in total DNA modification.

These observations make me think BAP1 has a more interesting role in establishing the mature neuronal epigenome than we might have appreciated from looking at the individual assays.

The part I'm comparatively confident about is **the existence of these distinct responses and their spatial organization**. The part I'm much less confident about is precisely how BAP1 produces them.

And I think that distinction is going to be important when you talk to Cole.

## 1. What did we actually know going in?

I want to establish this first because it's easy to read a comprehensive report and come away impressed by things the lab already knew.

Before Astra, you had already established or observed that:

- BAP1 loss leads to substantial redistribution of H2AK119ub, particularly toward active regulatory elements.
- Many of those elements lose H3K27ac and other features associated with active chromatin.
- Some acquire H3K27me3.
- There are substantial changes in gene expression and three-dimensional genome organization.
- Adult gene bodies frequently gain 5mC and lose 5hmC.
- The methylation phenotype appears related to normal neuronal maturation.
- H2AK119ub and DNA methylation changes are associated.

You also had a very reasonable molecular hypothesis connecting these observations.

BAP1 normally removes H2AK119ub. DNMT3A1 can recognize H2AK119ub-bearing nucleosomes. Perhaps, when BAP1 is removed, the accumulation of H2AK119ub at inappropriate locations redirects DNMT3A1, leading to inappropriate DNA methylation. Changes in TET-dependent oxidation might help explain what happens to 5hmC.

That's essentially the model described in the [original scientific context](astra-bap1/CONTEXT.md#883) and discussed in the [December 17 conversation with Cole and Jai (line 326)](astra-bap1/astra-sources/research/12-17-transcript.md#L326).

I think the investigation has given you substantially better reasons to believe parts of that model, and substantially better reasons to question others.

The most consequential discovery is that **several observations we were tempted to explain through the same molecular pathway behave quite differently when we examine them together.**

---

# 2. The finding that surprised me most

If I were sitting down with Cole tomorrow, this is the first figure I would put on the screen.

[Original figure and analysis](research/reviews/synthesis_maturation/README.md) · [Underlying measurements](research/reviews/synthesis_maturation/results/figure_values.tsv)

For now, just look at **panel A**.

The investigators identified two groups of genomic regions that normally acquire considerable CG modification during development. They matched them on their normal developmental methylation, the magnitude of the H2AK119ub increase following BAP1 loss, and several other genomic properties.

The groups differ in what happens to their chromatin in the mutant.

- **Purple, KR.** Regions that gain H3K4me3 and RING1B. They also tend to become more accessible.
- **Green, Ac.** Regions that lose H3K27ac. They also tend to become less accessible.

Now look at what happens to their DNA.

|Total modified CG at the center|Purple|Green|
|---|--:|--:|
|P12 control|29.81%|29.43%|
|P12 mutant|29.94%|32.37%|
|Adult control|63.77%|64.28%|
|**Adult mutant**|**56.16%**|**71.69%**|
|H2AK119ub change in adults|+0.753 log₂|+0.754 log₂|

That last row is what makes this so interesting to me.

The two groups experience essentially identical measured increases in H2AK119ub. They normally reach essentially identical levels of DNA modification.

And yet the adult mutant separates them by **15.5 percentage points**.

One group falls considerably short of its normal developmental endpoint. The other overshoots it.

### Why the external data make this so much more convincing

My immediate objection to the original Astra finding would have been that the investigators deliberately matched the two groups on normal methylation. Of course they look similar in controls. Perhaps we have selected two rather different kinds of loci that happen to look similar in these particular animals.

Phase 2 addressed that objection beautifully.

The investigators took those same genomic regions and examined normal methylation in three other studies, spanning granule cell precursors, young granule neurons, mature granule neurons and aged cerebellum.

Look at the upper half of panel A.

**The two groups stay remarkably close to one another across all of those normal reference measurements.** The largest difference in any of the seven external profiles is 0.64 percentage points.

And then look at the adult mutant.

That is a genuinely striking divergence.

The external studies didn't contribute to the original matching. They therefore tell us something new about the ordinary biology of these locations. They also make a simple developmental delay a particularly unsatisfactory explanation.

A younger cerebellum would have less modification at both groups of sites. It would struggle to explain why one group overshoots its normal adult endpoint while the other falls short.

### And it gets more interesting when you zoom out

In a closely related analysis using a slightly broader set of covered sites, Astra measured the DNA surrounding each of these elements.

|Adult mutant minus control|Center, 500 bp|1–2 kb away|3–12.5 kb away|
|---|--:|--:|--:|
|H3K4me3/RING1B gain|**−7.52**|+0.25|**+1.24**|
|H3K27ac loss|**+7.29**|+3.78|**+2.88**|

All values are percentage points of total modified CG.

[Spatial analysis](research/investigations/discordance/cores.md) · [Individual pool estimates](research/synthesis/data/position.tsv)

The purple group's surroundings actually **gain** modified DNA, while the center loses it.

If you measured the entire 25 kb region you would see a change of just +0.27 percentage points. You could easily conclude that very little had happened there.

You would have missed an extraordinary local phenotype.

### My biological interpretation

My working hypothesis is that there are changes in the broader chromatin environment that favor DNA methylation, while the regulatory state of an individual element influences whether that element participates in the surrounding response.

An element that loses activity might become more permissive to methylation. An element that retains or gains regulatory occupancy might remain relatively inaccessible to productive methylation, even in a neighborhood where modification is increasing.

There are several molecular ways this could happen, including the histone environment, transcription factor occupancy, nucleosome organization and interactions with DNA-modifying enzymes.

I find this a much more interesting hypothesis than a simple relationship in which a certain quantity of H2AK119ub produces a corresponding quantity of DNA methylation.

There is an important limitation, though. These groups were selected using their **mutant chromatin responses**. They're a minority of the eligible regions, and the investigators deliberately searched for informative differences. Additional matching on mutant chromatin characteristics can change the signs of the group averages.

We have convincing evidence that these different outcomes exist. We haven't demonstrated which property causes the difference.

---

# 3. The finding that changes how I would interpret the methylation paper

I agree very strongly with Fable's final review on this point.

**We need to think about two distinct properties of DNA modification.**

This sounds like a relatively mundane mathematical distinction. I think it has enormous consequences for the biological interpretation.

### How much DNA is modified?

At a CG, we can measure the proportion of cytosines that carry either 5mC or 5hmC.

\[ \text{Modified CG} \approx \text{5mCG}+\text{5hmCG} \]

### How is that modification distributed between the two chemical forms?

Among cytosines that carry one of those modifications, we can ask what proportion is hydroxymethylated.

\[ \text{5hmCG share} = \frac{\text{5hmCG}}{\text{5mCG}+\text{5hmCG}} \]

The first quantity describes the abundance of modified DNA. The second describes its chemical composition.

You were already examining versions of these quantities before Astra. What I think the investigation discovered is **just how differently they behave biologically**.

Consider these actual results from the adult evoC data.

|Adult mutant minus control|3,171 long gene bodies|16,127 H2AK119ub gain peaks|
|---|--:|--:|
|5mCG|+1.16|+2.52|
|5hmCG|−1.15|+0.60|
|**Total modified CG**|**+0.01**|**+3.13**|
|**5hmCG share**|**−1.44**|**−1.26**|

Changes are in percentage points. The total includes a small number of modified calls whose chemical type was unresolved.

[Chemical decomposition and methods](research/investigations/discordance/chemistry.md) · [Underlying table](research/investigations/discordance/results/composition.tsv)

Look at the first column.

Across long genes, the average increase in 5mC is almost exactly offset by the decrease in 5hmC. The total amount of modified DNA barely changes on average.

Now look at the second column.

At H2AK119ub gain peaks, **both 5mC and 5hmC increase on average**. Yet the proportion of modified cytosines that carry 5hmC decreases there too.

How can that happen?

Imagine you start with 100 cytosines.

||5mC|5hmC|Total modified|5hmC share|
|---|--:|--:|--:|--:|
|Control|30|10|40|25%|
|Mutant|39|11|50|22%|

You have more 5hmC than before, but a smaller share of your modified DNA is hydroxymethylated.

This hypothetical example illustrates something that is actually happening in your data.

### Why I think this challenges the lab's model

In the December 17 discussion, Cole describes a fairly intuitive sequence of relationships. Ubiquitin regulates 5mC, and 5hmC generally moves in opposition to 5mC.

I would push back on the second part.

The inverse relationship is a very prominent property of the gene-body analysis. It is considerably less general than that interpretation suggests.

In fact, when Astra examined 2,351 genes containing H2AK119ub gain peaks, it found the following average changes **within the same genes**.

||Within H2AK119ub gain peaks|Elsewhere in those genes|
|---|--:|--:|
|5mCG|+1.36|+1.77|
|5hmCG|**+0.36**|**−1.36**|
|Total modified CG|+1.72|+0.41|

[Same-gene comparisons](research/investigations/discordance/chemistry.md#inside-and-outside-the-gain-peaks-of-the-very-same-gene)

That is a pretty profound qualification to the story.

You could measure the whole gene, observe 5mC increasing and 5hmC decreasing, identify an H2AK119ub gain peak in the gene, and reasonably propose that the local H2AK119ub gain is responsible for both changes.

Then you zoom in on the peak and discover that 5hmC is actually increasing there.

The starting methylation levels and accessibility of the two regions explain part of that difference. Matching those properties substantially attenuates the contrast. So I wouldn't claim that H2AK119ub causes a local increase in 5hmC either.

But I absolutely would reconsider how we interpret the gene-body phenotype.

**The reciprocal gene-body changes are much better evidence for an altered balance between DNA modifications than they are for increased net deposition of modified DNA.**

That doesn't establish reduced TET activity. It doesn't establish that the same molecules are exchanging one modification for another. And it doesn't mean every individual gene maintains constant total modification.

It changes the question we should be asking about those genes.

---

# 4. What combining the assays actually taught us

Jai raised a really good question during the December 17 meeting. If all of these assays are measuring consequences of the same underlying change in chromatin state, how much additional biological information does each one really provide?

I think Astra found a particularly compelling answer to that question.

[Analysis and explanation](research/reviews/synthesis_region_check/README.md) · [Numerical results](research/reviews/synthesis_region_check/results/response_rank.tsv)

The investigators divided the genome into approximately 85,000 regions of 25 kb each.

They compared changes in two different DNA measurements against changes measured by two other assays, using separate animals for the predictors and the DNA outcomes.

Here is the entire argument in four numbers.

||Change in total modified CG|Change in 5hmCG share|
|---|--:|--:|
|Change in CAC modification, adult EM-seq|**0.392**|0.009|
|Change in chromosome compartment score, P13 Hi-C|0.037|**0.439**|

These are Pearson correlations.

The same kind of separation appears when you look at adult H2AK119ub.

||Change in total modified CG|Change in 5hmCG share|
|---|--:|--:|
|Change in H2AK119ub|**0.423**|−0.055|
|Change in compartment score|0.083|**0.438**|

These are rank correlations from the [regional analysis](research/investigations/discordance/regional.md).

I find this incredibly informative.

The genomic regions that gain total modified CG tend to be the regions that gain H2AK119ub and non-CG methylation.

The genomic regions that change their hydroxymethylated share tend to be associated with changes in chromosome compartment identity, transcription and the normal activity of genes.

Those are substantially different relationships.

They sometimes coincide, especially at the extreme end of the methylation response. But throughout much of the genome, knowing what happened to one quantity tells you relatively little about what happened to the other.

### What I think this means biologically

I suspect we're seeing at least two distinguishable consequences of BAP1 loss.

**One concerns where DNA becomes modified.** This is where I would focus my attention on DNMT3A, H2AK119ub, regulatory accessibility and the surrounding histone environment.

**The other concerns how neurons establish the characteristic chemical composition of their mature gene bodies.** This is where I would focus on developmental acquisition of 5hmC, transcriptional programs, TET-dependent processes and neuronal maturation.

I'm deliberately saying two distinguishable consequences. A single upstream perturbation could produce both through context-dependent effects.

I think it would be premature to assign each one to a separate enzyme or molecular pathway.

Nevertheless, this is precisely the kind of result I think you and Cole were hoping for when you decided to give Astra access to all of the modalities. The individual datasets contained these relationships. It took comparing the assays at appropriate genomic scales to appreciate how much the relationships differ.

---

# 5. What I find most convincing

There are four conclusions I would feel genuinely comfortable defending in a lab meeting.

## A. BAP1 normally limits H2AK119ub accumulation at active regulatory elements

This is probably the most secure chromatin finding in the entire investigation.

Opus showed that the relative increase in H2AK119ub is graded according to the normal activity of the locus. The more strongly acetylated the element, the larger the average H2AK119ub increase following BAP1 loss.

The effect is already present at P12.

Across all four adult collection dates, active elements gained H2AK119ub relative to unmarked chromatin, with an average difference of +0.49 log₂ units. That particular comparison survives the normalization disagreements.

[Opus report](research/OPUS_REPORT.md) · [Chromatin redistribution figure](research/investigations/ub_composition/figures/ub_composition_main.png)

This result also makes biological sense to me. It suggests an important consequence of BAP1 activity in normal neurons is maintaining the chromatin environment at loci that are actively being used.

I think this is a stronger and more precise foundation for the histone paper than some of the broader claims about genome-wide redistribution.

## B. The adult DNA phenotype cannot be explained entirely by a simple developmental delay

I think this question deserves particular attention because of Cole's earlier interest in whether the adult mutant phenotype opposes the normal developmental trajectory.

There is a real sense in which it does.

For example, look at the 584 genes with the highest normal H3K27ac in the external granule neuron reference.

|Mean 5hmCG|P12|Adult|
|---|--:|--:|
|Control|8.21%|24.91%|
|Mutant|8.22%|22.63%|

The mutant acquires approximately **86% of the normal developmental increase**.

[Developmental comparison](research/investigations/gene_contacts/scale.md)

That is consistent with incomplete acquisition of a normal mature epigenetic feature.

But those regulatory elements we examined earlier tell a different story. Some acquire more modification than any of the corresponding normal developmental populations.

And the normal-reference analysis formally tested the extent to which changes in the mixture of measured developmental states could account for the spatial divergence. The observed contrast was 13.36 percentage points. The largest change obtainable by switching among those normal profiles was 2.35 points.

[Developmental mixture analysis](research/reviews/synthesis_maturation/README.md)

So my interpretation is that **some features of the mutant cerebellum resemble incomplete maturation, while others represent a departure from the ordinary developmental trajectory.**

I find that much more biologically interesting than saying the mutant is developmentally delayed.

## C. The long-distance Polycomb-associated folding phenotype is real and emerges early

I don't want the DNA results to overshadow this discovery.

The Hi-C analysis selected the 430 strongest H3K27me3-enriched regions using control chromatin, independently of which contacts were detected. It then asked whether these regions preferentially interact with one another, accounting for their overall contact opportunities.

|Contact preference among these regions|P13 mutant vs control|Adult mutant vs control|
|---|--:|--:|
|At least 3 Mb apart|−20.6%|−23.7%|
|On different chromosomes|−22.7%|−25.1%|

Every mutant library was below every control library for both distant comparisons at both ages.

[Hi-C investigation](research/reviews/synthesis_contacts/README.md) · [Figure](research/reviews/synthesis_contacts/figures/preference.png)

There are only three libraries per genotype at each age, which limits the statistical certainty. But the consistency across these comparisons is compelling.

What surprised me even more is that these regions show almost no average change in total modified CG in adults, approximately +0.09 percentage points, despite substantial changes in folding.

This is another reason I'm reluctant to force every modality into one linear molecular pathway.

There appears to be a substantial disturbance of the organization of repressed chromatin alongside the changes at active chromatin. I think that deserves to remain an important biological finding in its own right.

## D. The methylation response depends strongly on the local regulatory environment

The strongest challenge to an overly simple H2AK119ub recruitment model comes from deliberately examining sites where H2AK119ub and H3K27ac disagree.

Astra found the following changes at the accessible centers of matched regulatory elements.

|Chromatin response|Change in total modified CG|
|---|--:|
|Neither mark changes substantially|+1.79|
|H2AK119ub increases principally|+1.46|
|H3K27ac decreases principally|+5.24|
|Both changes occur|+4.97|

[Matched four-group comparison](research/investigations/discordance/README.md)

Look at how the rows group together.

Knowing whether acetylation fell is much more informative about the DNA change at the center than knowing whether H2AK119ub rose.

Move 1–2 kb away, and H2AK119ub starts providing additional information.

I think this is one of the most useful findings for designing future mechanistic work. It tells us that our answer to the question _does H2AK119ub predict methylation?_ depends considerably on where we place the ruler.

---

# 6. What I'm least convinced by

## That H2AK119ub is directly recruiting DNMT3A1 and thereby causing the observed DNA changes

I think Cole's hypothesis is absolutely worth pursuing. There is a biochemical rationale for it, and several observations from this investigation make it attractive.

The regional correspondence between H2AK119ub, total modified CG and CAC modification is particularly interesting. The fact that this association persists in some regions without detectable transcription makes me reluctant to explain everything through transcription alone.

But consider two possible explanations.

**Direct recruitment**

BAP1 loss → H2AK119ub accumulation → increased DNMT3A1 binding → increased DNA methylation.

**Activity-mediated changes**

BAP1 loss → altered regulatory activity and occupancy → altered access of DNA to DNMT3A → increased DNA methylation.

Both could also operate together.

The four-group comparison gives me considerably more respect for the second explanation than I would have had before this investigation.

There's another complication. The biochemical literature reviewed during Phase 2 distinguishes DNMT3A1 binding to an ubiquitinated nucleosome from its ability to productively methylate the associated DNA. An increase in binding does not necessarily entail increased catalytic activity.

[Mechanistic evidence review](research/reviews/synthesis_mechanism/README.md)

We haven't measured DNMT3A1 occupancy in these animals. We haven't selectively disrupted its ability to recognize H2AK119ub. We haven't established the temporal order of the local changes.

I would defend the association enthusiastically. I would present recruitment as a serious hypothesis.

## That reduced TET activity explains the gene-body phenotype

I am even less convinced by the specific suggestion that reduced **Tet expression** explains it.

This was an unresolved disagreement in the original scientific context. Jai remembered no adult expression differences, while the methylation paper outline proposed reduced TET expression.

The reanalysis supports Jai's recollection.

|Gene|Adult mutant vs control log₂ fold change|Adjusted p-value|
|---|--:|--:|
|Tet1|+0.129|0.609|
|Tet2|+0.030|0.934|
|Tet3|+0.001|0.998|

[RNA analysis and original workbook comparison](research/FINDINGS.md#is-there-an-rna-explanation-for-the-5hmcg-decrease)

That leaves room for changes in protein abundance, localization, recruitment, accessibility, cofactors or enzymatic activity.

It also leaves room for an explanation involving the normal developmental accumulation of 5hmC.

I would drop reduced Tet transcription from the explanation unless new evidence emerges. I would keep TET biology very much in the discussion.

## That Polycomb is being physically redistributed from one compartment to another through depletion of a limiting pool

This is where I think Opus made one of its most consequential contributions.

The original idea is appealing. BAP1 loss permits H2AK119ub accumulation in euchromatin, Polycomb machinery becomes redistributed toward those regions, and canonical Polycomb domains consequently lose some of their machinery and organization.

That might be happening.

The problem is that the apparent absolute losses at some repressed loci are sensitive to how the CUT&RUN data are normalized. The lab's percentile normalization shifts adult mutant H2AK119ub measurements downward by approximately 0.28 log₂ units relative to depth normalization.

That is enough to change the interpretation of several comparisons.

The strongest H3K27me3 domains do lose H2AK119ub _relative to weaker domains_, and their long-distance contacts weaken. Those are meaningful observations.

Whether a limited supply of RING1B or another Polycomb component is physically being taken from those domains and redirected to active elements remains unresolved.

[Opus closing audit](research/reviews/opus_audit/SUMMARY.md) · [Cole's experimental notes](research/memory/pi_notes.md)

## That the strand asymmetry result reveals a new enzymatic mechanism

I thought this was a genuinely creative direction in the original investigation.

The aggregate sequence-associated difference between the two sides of CpGs shrinks in the mutant. There is agreement in the average effect across chemistries.

However, the correlation between the measured changes at individual CpGs across those assays is only **0.072**. Simpler proportional models also account for a considerable amount of the aggregate behavior.

[Original strand investigation](research/FINDINGS.md#strand-evidence)

I think Astra was right to demote this finding during Phase 2. I wouldn't discard the observation, but I wouldn't invest much of our conceptual effort in it at this point.

---

# 7. The biggest unresolved problem in the entire investigation

There's one objection that I think we need to keep returning to throughout our discussions.

**How much of what we are looking at is happening inside an individual developing granule neuron?**

We sometimes speak as though we have measured the chromatin, methylation, transcription and genome organization of the same cells at different points in their development.

What we actually have are bulk cerebellar preparations enriched for granule nuclei, collected from different animals, at different ages, with varying overlap between assays.

For the adult DNA measurements:

- There are 24 mice.
- There are four measured pools per genotype, each containing three mice.
- Adult evoC and deep EM-seq use those same 24 mice.
- The four pilot mice are also represented in the pools.
- There is no independent adult Bap1-mutant DNA cohort in this investigation.

[Experimental cohort reconstruction](research/investigations/cohorts/README.md)

There is also no Cre-positive, Bap1-intact control in the DNA or Hi-C studies, and we have incomplete information about recombination across the granule cell population.

[Genotype audit](research/reviews/opus_audit/genotype_sweep_dna_hic_rna/README.md)

Imagine that BAP1 loss alters the relative abundance of different granule neuron maturation states, or changes which nuclei we recover particularly well during isolation.

We could observe coherent changes in gene expression, DNA methylation, chromatin accessibility and chromosome organization simply because the populations we are measuring differ.

The assays would agree beautifully.

And we might still be wrong about the molecular mechanism operating within any individual neuron.

I think the matched regulatory center result gives us a strong reason to reject one relatively simple version of that explanation. It doesn't exclude the possibility that BAP1 loss generates an unusual neuronal state, changes the distribution of cellular identities, or affects particular granule neuron populations more than others.

This is the most serious remaining challenge to my own preferred interpretation.

It's also why I think another round of increasingly sophisticated analysis of the current bulk endpoints would have diminishing scientific returns.

---

# 8. Where I agree and disagree with the investigators

Having read the whole sequence, I think each investigator contributed something different.

|Investigator|What I think they contributed most|
|---|---|
|**Astra, first investigation**|Found the unexpected divergence between regions with similar normal development and H2AK119ub responses.|
|**Opus**|Established which chromatin redistribution claims survive changes in normalization and exposed how much interpretation depended on the measurement scale.|
|**Fable, first review**|Identified the importance of separating modified DNA abundance from chemical composition and proposed useful tests of competing explanations.|
|**Astra, Phase 2**|Established the spatial organization of the responses and tested several explanations against each other.|
|**Fable, final review**|Recognized which mechanistic interpretations had failed and made an unusually clear distinction between what the data measure and what we infer from them.|

I broadly agree with [Fable's final review](research/reviews/FABLE_FINAL.md) that separating the two properties of DNA modification is more important than the particular reversal of the 5hmCG contrast that [Astra leads with](research/SYNTHESIS.md).

Astra's observation that highly active genes lose more 5hmCG overall while their most acetylated positions lose less is fascinating. But it becomes considerably less mysterious once you separate the local increase in modified DNA from the broader decrease in hydroxymethylated share.

I would teach that result as an example of why the distinction matters.

Where I differ from both of them is that **I would lead the biological discussion with the regulatory elements that normally mature together and diverge in the mutant.**

The amount-versus-share distinction gives us the conceptual framework for interpreting the data.

The divergence of normally similar elements gives us a biological phenomenon that demands an explanation.

I think those two findings together are the intellectual center of the investigation.

---

# 9. The model I currently have in my head

If I had to synthesize everything into one working biological explanation, it would be something like this.

During normal postnatal neuronal development, the genome undergoes extensive changes in regulatory activity, transcription, histone modifications, DNA methylation and three-dimensional organization.

BAP1 helps maintain the appropriate distribution of H2AK119ub during that process, particularly at active regulatory elements.

When BAP1 is lost, active chromatin experiences an abnormal accumulation of H2AK119ub. Many regulatory elements lose acetylation and activity. Some retain or acquire a different regulatory state. The strongest Polycomb-associated regions also become less preferentially associated with one another over long genomic distances.

As development proceeds, the DNA modification landscape diverges.

- **Across genomic neighborhoods**, there is a tendency toward increased CG and non-CG modification in regions experiencing increased H2AK119ub.
- **At individual regulatory elements**, the local chromatin environment strongly influences whether the center gains or loses modification relative to its normal developmental endpoint.
- **Across active genes**, the ordinary developmental accumulation of 5hmC is altered, producing a change in chemical composition that can extend across a transcription unit.

I suspect that these responses are related through the disruption of normal neuronal gene regulation. I think direct interactions between histone modifications and DNA methyltransferases may contribute to some of them.

I don't yet know how much of the relationship is mediated by transcription, how much involves direct chromatin recognition, or how much reflects an altered developmental state of the neurons themselves.

That's where I would place the frontier between our evidence and our hypotheses.

## What I would actually say to Cole

If you had two minutes at the beginning of a meeting, I would say something along these lines:

> We found that the methylation phenotype following BAP1 loss has two distinguishable components. The amount of modified DNA changes in association with H2AK119ub, non-CG methylation and local regulatory activity. The balance between 5mC and 5hmC changes much more closely with gene activity and normal neuronal maturation.
> 
> The most surprising result was that we could identify regulatory regions that normally acquire almost identical amounts of DNA methylation throughout development and experience essentially identical increases in H2AK119ub in the mutant. In adulthood, one group falls well below its normal methylation level while the other substantially exceeds it. In some cases, the center of an element loses methylation while the surrounding DNA gains it.
> 
> That suggests that the local regulatory environment matters enormously for how a region responds to H2AK119ub accumulation. It also means that the reciprocal 5mC and 5hmC changes across gene bodies may have a different explanation from the methylation increases at H2AK119ub gains.
> 
> We still have a very plausible DNMT3A recruitment hypothesis, but we now have much more specific observations that any proposed mechanism needs to explain.

---

I think the investigation accomplished what you originally asked it to do. It found relationships that were difficult to appreciate from the individual analyses, challenged several interpretations the lab had been considering, and produced a much more discriminating set of biological questions.

Perhaps my favorite thing about the result is that it makes the biology **more interesting**.

Going in, there was a fairly intuitive question about whether H2AK119ub recruits DNMT3A and thereby changes DNA methylation.

Coming out, I find myself asking something more fundamental.

**How does a developing neuron determine which parts of its genome should acquire DNA methylation, which should remain relatively protected from it, and how does BAP1 help it make those distinctions?**

I think your data give us a rather unusual opportunity to investigate that question.

And that's where I'd like to start building our understanding together.

I've left the entire vault unchanged, including `discussion/`, as requested. For this conversation, I've treated the completed Phase 2 synthesis and Fable's closing review as the latest available scientific record, and checked the key comparisons against their supporting tables. My interpretation is based on those existing local materials, without running any additional analyses.