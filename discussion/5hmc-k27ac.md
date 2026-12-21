# Is the apparent gain of 5mC a failure of developmental demethylation?

Discussion of the H3K27ac-stratified DNA modification results following Bap1 deletion, and what they might tell us about the balance between methylation and TET-mediated oxidation during cerebellar maturation.

[Main synthesis](../../SYNTHESIS.md) · [Underlying analysis](../../investigations/gene_contacts/scale.md) · [Per-sample measurements](../../investigations/gene_contacts/results/fifth_samples.tsv.gz)

## Where this discussion started

The original observation seemed somewhat paradoxical.

Genes with high normal H3K27ac lose more 5hmC following Bap1 deletion. However, within those genes, the most acetylated regions are relatively spared from 5hmC loss, despite experiencing the largest decrease in the hydroxymethylated share of modified CG.

Understanding this required separating three questions.

1. How much modified cytosine is present?
2. How much of that modified cytosine is hydroxymethylated?
3. How did those quantities normally change during development?

The third question substantially changes how I interpret the first two.

**The adult mutant excess of 5mC occurs in regions that normally undergo particularly extensive developmental loss of 5mC. Both genotypes lose 5mC during maturation, but mutants lose considerably less.**

This raises the possibility that some of the apparent hypermethylation reflects incomplete establishment of the mature DNA modification landscape.

---

## What do high and low H3K27ac mean?

The distinction is important because there are two levels of comparison.

### Between genes

We ranked 2,922 eligible protein-coding genes by their mean H3K27ac signal in an external normal granule-cell reference near P20 from [Zhao et al.](https://doi.org/10.1038/s41556-026-02043-2).

The highest fifth contains 584 genes. These are the genes considered throughout this discussion.

### Within genes

Within each of those 584 genes, we ranked eligible 5 kb intervals by their local H3K27ac signal from the same normal reference.

| Category | Definition |
|---|---|
| High K27ac | Highest 20% of eligible intervals within each gene |
| Low K27ac | Lowest 20% of eligible intervals within each gene |

Each category contains 2,441 intervals, with equal weighting across genes.

These are fixed genomic positions evaluated in all four DNA cohorts. The classification uses neither mutant acetylation nor the DNA modification response.

Low K27ac is therefore relative to the rest of an already highly acetylated gene. It does not necessarily imply constitutive heterochromatin or transcriptional inactivity.

I am using acetylation as an indication of the normal local chromatin environment. Accessibility, transcriptional activity and acetylation are related but separable properties.

[Ranking and analysis methods](../../investigations/gene_contacts/scale_methods.md)

---

## Understanding the measurements

For simplicity, I use 5mC and 5hmC throughout, referring specifically to CG-context measurements.

| Measurement | Meaning |
|---|---|
| 5mC | Percentage of measured CGs carrying 5-methylcytosine |
| 5hmC | Percentage of measured CGs carrying 5-hydroxymethylcytosine |
| Total modC | Percentage of measured CGs classified as modified |
| 5hmC share | Percentage of classified 5mC + 5hmC that is hydroxymethylated |

The hydroxymethylated share is

$$
F = \frac{5hmC}{5mC + 5hmC}
$$

The change in share is

$$
\Delta F =
\frac{5hmC_{mut}}{5mC_{mut}+5hmC_{mut}}
-
\frac{5hmC_{ctrl}}{5mC_{ctrl}+5hmC_{ctrl}}
$$

It is different from taking the ratio of the changes themselves.

$$
\Delta F \neq \frac{\Delta 5hmC}{\Delta 5mC+\Delta 5hmC}
$$

The numerator and denominator of each original fraction are positive. The difference between the fractions can be negative.

Biologically, I find it useful to think of the share as the balance between methylated and hydroxymethylated cytosines. Calling it a demethylation ratio can be misleading because it does not measure the rate of demethylation.

Two technical details matter when reading the tables.

- Total modC includes a small number of modified calls whose chemical identity was unresolved. Consequently, it can differ slightly from the sum of classified 5mC and 5hmC.
- The shares are calculated before averaging. Dividing the displayed group means will not necessarily reproduce the reported mean share.

All changes below are in percentage points. Small discrepancies from subtraction of displayed values reflect rounding.

---

## 1. What happens during normal development?

Start with the controls alone.

| Measurement | Low K27ac P12 | Low K27ac adult | Change | High K27ac P12 | High K27ac adult | Change |
|---|---:|---:|---:|---:|---:|---:|
| Total modC | 83.74% | 86.47% | +2.74 | 63.78% | 61.23% | −2.55 |
| 5mC | 77.13% | 66.19% | −10.94 | 53.77% | 34.74% | −19.03 |
| 5hmC | 6.33% | 20.08% | +13.75 | 9.79% | 26.33% | +16.54 |
| 5hmC share | 7.84% | 23.97% | +16.13 | 16.47% | 44.72% | +28.26 |

Both categories undergo substantial chemical maturation. They lose 5mC and accumulate 5hmC.

However, the highly acetylated regions undergo a considerably larger redistribution of modified cytosine toward 5hmC.

### Low K27ac

These regions already have high total modification at P12. During development, their increase in 5hmC exceeds their decrease in 5mC, and total modification rises modestly.

### High K27ac

These regions begin with considerably less 5mC and a higher hydroxymethylated share.

During maturation, they lose approximately 19 points of 5mC while accumulating approximately 16.5 points of 5hmC. Total modification decreases slightly.

By adulthood, nearly 45% of their classified modified CG is hydroxymethylated.

This is particularly interesting because the regions with the lowest adult methylation are also the regions undergoing the greatest developmental decline in methylation.

One possible explanation is that establishing their mature chemical state requires substantial TET-mediated oxidation.

Whether maintaining that state subsequently requires continuous high TET activity is a separate question.

---

## 2. What happens during mutant development?

The same positions in Bap1 mutants give the following measurements.

| Measurement | Low K27ac P12 | Low K27ac adult | Change | High K27ac P12 | High K27ac adult | Change |
|---|---:|---:|---:|---:|---:|---:|
| Total modC | 83.26% | 85.89% | +2.63 | 63.68% | 65.78% | +2.09 |
| 5mC | 76.60% | 68.26% | −8.34 | 53.70% | 40.14% | −13.56 |
| 5hmC | 6.39% | 17.42% | +11.03 | 9.77% | 25.47% | +15.69 |
| 5hmC share | 7.98% | 20.95% | +12.98 | 16.49% | 40.26% | +23.77 |

The mutants retain much of the normal developmental program.

They still lose substantial amounts of 5mC. They still accumulate substantial amounts of 5hmC. Their hydroxymethylated share still increases.

The magnitude of all three changes is attenuated.

The most striking directional difference concerns total modified CG in highly acetylated regions. Controls undergo a net decrease, whereas mutants undergo a net increase.

---

## 3. Did mutants already start with more 5mC?

This was the question that changed my interpretation of the adult phenotype.

### High K27ac

| Genotype | P12 5mC | Adult 5mC | Developmental change |
|---|---:|---:|---:|
| Control | 53.77% | 34.74% | −19.03 |
| Mutant | 53.70% | 40.14% | −13.56 |
| Mutant − control | −0.07 | +5.40 | +5.47 |

### Low K27ac

| Genotype | P12 5mC | Adult 5mC | Developmental change |
|---|---:|---:|---:|
| Control | 77.13% | 66.19% | −10.94 |
| Mutant | 76.60% | 68.26% | −8.34 |
| Mutant − control | −0.53 | +2.08 | +2.61 |

The highly acetylated regions have essentially identical starting methylation levels at P12.

By adulthood, mutant methylation is 5.40 points higher than control methylation.

```text
                    P12                 Adult

High K27ac

Control            53.77% ────────────→ 34.74%    −19.03
Mutant             53.70% ────────────→ 40.14%    −13.56


Low K27ac

Control            77.13% ────────────→ 66.19%    −10.94
Mutant             76.60% ────────────→ 68.26%     −8.34
```

The apparent adult methylation gain is therefore compatible with a smaller developmental decline in methylation.

This distinction matters when discussing deposition. More 5mC in the adult mutant does not establish that more 5mC was deposited during development.

It could also reflect reduced oxidation or removal of methylation that would ordinarily disappear.

---

## 4. How does the genotype effect develop across all measurements?

The following tables compare mutant minus control at each age.

The final column represents the change in the genotype effect between ages, equivalent to the difference between the two developmental trajectories.

### High K27ac regions

| Measurement | P12 mutant − control | Adult mutant − control | Age × genotype |
|---|---:|---:|---:|
| Total modC | −0.10 | +4.55 | +4.64 |
| 5mC | −0.07 | +5.40 | +5.47 |
| 5hmC | −0.02 | −0.87 | −0.85 |
| 5hmC share | +0.02 | −4.47 | −4.49 |

### Low K27ac regions

| Measurement | P12 mutant − control | Adult mutant − control | Age × genotype |
|---|---:|---:|---:|
| Total modC | −0.48 | −0.59 | −0.11 |
| 5mC | −0.53 | +2.08 | +2.61 |
| 5hmC | +0.06 | −2.66 | −2.72 |
| 5hmC share | +0.14 | −3.01 | −3.15 |

The distinction between these two environments becomes clearer when looking at the developmental differences.

**In low K27ac regions**, the smaller decline in 5mC is almost exactly balanced by the smaller rise in 5hmC.

**In high K27ac regions**, the smaller decline in 5mC is considerably larger than the deficit in 5hmC accumulation.

The resulting difference in total modification is substantial.

| Developmental difference | Low K27ac | High K27ac |
|---|---:|---:|
| Less 5mC lost in mutants | 2.61 | 5.47 |
| Less 5hmC accumulated in mutants | 2.72 | 0.85 |
| Additional net change in total modC | −0.11 | +4.64 |

This suggests that the chemical explanation may differ between the two environments, even if they share an upstream perturbation.

### How certain are these developmental differences?

The existing analysis reports the following nominal 95% intervals across pools for the age-by-genotype contrasts.

| Measurement | Low K27ac | High K27ac |
|---|---:|---:|
| Total modC | −0.11 [−0.29, +0.08] | +4.64 [+4.01, +5.28] |
| 5mC | +2.61 [+1.97, +3.25] | +5.47 [+4.51, +6.43] |
| 5hmC | −2.72 [−3.34, −2.10] | −0.85 [−1.36, −0.33] |
| 5hmC share | −3.15 [−3.89, −2.42] | −4.49 [−5.49, −3.48] |

The low K27ac total modification difference is particularly informative. Most of the small adult deficit in total modC was already present at P12. There is little evidence that the developmental change in total modification differs between genotypes there.

That helps resolve an earlier concern about why reduced TET activity would cause total modC to decrease in the less acetylated regions.

The emerging developmental phenotype there is primarily a change in the balance between 5mC and 5hmC.

---

## 5. Why does the 5hmC share decrease more where 5hmC itself is relatively spared?

The adult comparisons initially seemed contradictory.

| Adult mutant phenotype | Low K27ac | High K27ac |
|---|---:|---:|
| 5mC | ↑ +2.08 | ↑↑ +5.40 |
| 5hmC | ↓↓ −2.66 | ↓ −0.87 |
| Total modC | ↓ −0.59 | ↑↑ +4.55 |
| 5hmC share | ↓ −3.01 | ↓↓ −4.47 |

The explanation is dilution.

### Low K27ac

The amount of 5hmC decreases substantially. However, total modified CG also decreases slightly, which cushions the decrease in the hydroxymethylated fraction.

### High K27ac

The amount of 5hmC decreases only modestly, but the amount of 5mC relative to controls increases substantially.

The remaining 5hmC constitutes a smaller proportion of a larger modified pool.

```text
High K27ac, adult

Control     34.74% 5mC + 26.33% 5hmC
                         ↓
Mutant      40.14% 5mC + 25.47% 5hmC
```

The share falls from 44.72% to 40.26%, even though the absolute amount of 5hmC is comparatively well preserved.

This is why I would be careful about interpreting the largest decrease in hydroxymethylated share as the location of the greatest impairment in TET catalysis.

The fraction is sensitive to changes in both substrate and product abundance.

---

## 6. What could TET activity explain?

My initial reasoning focused too heavily on the first oxidation step.

TET enzymes participate in several successive oxidation reactions.

```text
                  DNMT
Unmodified C ─────────────→ 5mC
                             │
                             │ TET
                             ↓
                           5hmC
                             │
                             │ TET
                             ↓
                           5fC
                             │
                             │ TET
                             ↓
                           5caC
                             │
                             │ TDG / base excision repair
                             ↓
                       Unmodified C
```

5fC and 5caC can both enter TDG-mediated repair pathways. The diagram is a simplified representation of active demethylation. 5hmC can also persist as a relatively stable modification.

The important point for interpreting our measurements is that TET participates in both producing 5hmC and oxidizing it further.

Our classified modified pool consists of 5mC and 5hmC. Further oxidation moves cytosines beyond those two measured chemical categories.

### If TET-mediated oxidation decreases

Several things could happen simultaneously.

- Less 5mC is converted into 5hmC.
- More 5mC remains available.
- Less 5hmC is produced.
- Less existing 5hmC is oxidized further.
- More cytosine may remain within the measured modified pool.

The net change in 5hmC depends on the relative changes in its production and consumption.

This means that reduced TET-mediated oxidation could produce both an excess of 5mC and relative preservation of 5hmC.

It could also contribute to increased total modC without requiring increased DNMT activity.

### A simple way of thinking about the balance

Consider three rates.

- **D** — deposition of 5mC.
- **O₁** — oxidation of 5mC into 5hmC.
- **O₂** — further oxidation of 5hmC.

Ignoring replication, repair of the measured species and other sources of change for the moment,

$$
\frac{d[5mC]}{dt} = D - O_1
$$

$$
\frac{d[5hmC]}{dt} = O_1 - O_2
$$

Adding the two gives

$$
\frac{d[5mC+5hmC]}{dt} = D - O_2
$$

The first oxidation step cancels because it redistributes cytosine within the measured pool.

This is the conceptual reason why a change in total modification cannot distinguish increased deposition from reduced further oxidation.

Both can produce the same net outcome.

[Iterative oxidation by TET proteins, Ito et al. 2011](https://doi.org/10.1126/science.1210597) · [TET oxidation and TDG-mediated repair, He et al. 2011](https://doi.org/10.1126/science.1210944)

---

## 7. Working biological hypotheses

### Hypothesis A — Impaired developmental oxidation

Highly acetylated regions normally undergo extensive developmental loss of 5mC and accumulation of 5hmC.

Suppose these regions require substantial TET-mediated oxidation to establish their mature methylation landscape.

If Bap1 deletion interferes with the recruitment, catalytic activity or local environment of TET enzymes, the mutant could retain methylation that controls ordinarily lose.

Reduced further oxidation could simultaneously preserve some 5hmC and increase the amount of modified cytosine remaining within the measured pool.

This hypothesis is attractive because it accommodates several observations together.

- Nearly identical P12 methylation levels in high K27ac regions.
- A smaller developmental decline in mutant 5mC.
- A smaller developmental increase in mutant 5hmC share.
- Relative preservation of absolute 5hmC at the most acetylated positions.
- A reversal in the developmental direction of total modC at those positions.

The RNA results provide little support for a general reduction in Tet transcription. Adult Tet1, Tet2 and Tet3 genotype estimates are near zero or positive in both RNA analyses.

That still leaves considerable room for changes in TET recruitment, localization, substrate access or catalytic activity.

[Tet expression results](../../FINDINGS.md#is-there-an-rna-explanation-for-the-5hmcg-decrease) · [External TET comparisons](../../investigations/tet_reference/README.md)

### Hypothesis B — Increased methylation deposition

An alternative is that the mutant deposits more 5mC during development, particularly at normally active regulatory regions.

TET-mediated oxidation could continue at approximately its original rate while additional methylation offsets part of the normal developmental loss of 5mC.

The adult mutant would then retain more 5mC, even though methylation had decreased from P12 in both genotypes.

This could also explain the dilution of 5hmC share.

One possibility is altered recruitment of DNMTs following changes in the local chromatin environment. A normally accessible region might provide opportunities for both methylation and oxidation, with the final methylation state determined by the balance between the two.

Accessibility alone does not establish which enzymes are recruited.

### Hypothesis C — A combination of both processes

Bap1 deletion could affect methylation deposition and oxidation simultaneously.

Changes in transcription, histone modifications, regulatory factor occupancy and chromatin organization could influence different enzymes in different directions.

This would be consistent with a broadly attenuated developmental redistribution toward 5hmC, accompanied by a more localized increase in total modified CG.

At present, the DNA measurements cannot uniquely distinguish these explanations.

---

## 8. Why are the low K27ac regions interesting?

Initially, I wondered whether less accessible regions might experience both reduced TET catalysis and reduced DNMT deposition.

If access to those regions is restricted, perhaps neither enzyme operates there as extensively as it does in the more active regions.

The control measurements complicate this in an interesting way.

Low K27ac regions already carry substantially more methylation.

| Normal adult measurement | Low K27ac | High K27ac |
|---|---:|---:|
| Total modC | 86.47% | 61.23% |
| 5mC | 66.19% | 34.74% |
| 5hmC | 20.08% | 26.33% |
| 5hmC share | 23.97% | 44.72% |

There is considerably less unmodified substrate available for additional net modification in the low K27ac regions.

They also undergo a smaller normal developmental decline in 5mC.

The mutant developmental difference in these regions is almost a one-for-one exchange between the 5mC excess and the 5hmC deficit.

```text
Developmental difference in low K27ac regions

5mC       +2.61
5hmC      −2.72
Total     −0.11
```

This is compatible with reduced conversion of 5mC into 5hmC, with comparatively little change in the overall balance of deposition and removal.

In the high K27ac regions, the corresponding quantities are

```text
Developmental difference in high K27ac regions

5mC       +5.47
5hmC      −0.85
Total     +4.64
```

Here, redistribution between 5mC and 5hmC alone cannot explain the developmental phenotype.

Something also differs in the net balance of modified cytosine entering and leaving the measured pool.

This may be where the two chromatin environments differ most biologically.

---

## 9. What is H2AK119ub doing in these regions?

BAP1 normally participates in the removal of H2AK119ub. An obvious question is whether the regions undergoing the greatest disruption in DNA modification are also the regions experiencing the greatest redistribution of ubiquitin.

The existing analysis measured adult chromatin changes at these same positions.

The following values represent the mutant-control response in the high K27ac regions minus the response in the low K27ac regions, measured in percentile points.

| Chromatin measurement | High − low response |
|---|---:|
| H2AK119ub | +7.57 |
| H3K27ac | −3.92 |
| ATAC | +0.11 |

[Original chromatin contrasts](../../investigations/gene_contacts/results/scale_fifths_terms.tsv)

The normally highly acetylated regions therefore show a stronger relative increase in H2AK119ub and a stronger relative decrease in acetylation.

These are also the regions with the greatest attenuation of developmental 5mC loss.

The ATAC result is particularly worth remembering. The two groups show very little difference in their adult accessibility response on this measure.

That makes a simple explanation based entirely on physical accessibility less convincing. Histone modifications or the recruitment and activity of specific proteins could change without a correspondingly large difference in bulk ATAC signal.

One possible working model is

```text
Bap1 deletion
      ↓
Redistribution of H2AK119ub toward normally active regions
      ↓
Changes in local transcription and chromatin-associated proteins
      ↓
Altered balance of methylation and oxidation during maturation
      ↓
Incomplete developmental loss of 5mC
```

The main synthesis reports an H2AK119ub shift toward active regulatory sites by P12, making this temporal ordering plausible.

The causal steps remain hypothetical. We have not demonstrated direct interference with TET recruitment or increased DNMT recruitment at these positions.

An additional caveat is that an increase in H2AK119ub does not universally predict increased DNA methylation. The broader investigation contains substantial local exceptions.

---

## 10. Would H3K27me3 show the opposite pattern?

This is an interesting comparison because H3K27ac and H3K27me3 occupy the same lysine residue and are associated with different regulatory environments.

If the observed developmental phenotype depends on the normal activity of a region, we might predict that regions with high normal H3K27me3 would show some combination of

- A smaller developmental increase in 5hmC share.
- A smaller developmental decrease in 5mC.
- Less attenuation of that decrease following Bap1 deletion.
- A different relationship between H2AK119ub redistribution and DNA modification.

However, I would hesitate to treat H3K27me3 as the inverse of H3K27ac.

Polycomb-associated regions can include unmethylated CpG-rich regulatory elements. A region can be transcriptionally repressed while maintaining low DNA methylation through mechanisms quite different from those operating in active gene bodies.

This makes high H3K27me3 regions particularly informative for distinguishing low methylation associated with transcriptional activity from low methylation associated with Polycomb regulation.

### What we already know

The [existing Polycomb analysis](../../investigations/polycomb/readouts.md) finds that the adult H3K27me3 response is closely related to local H3K36me2 redistribution.

At distances of 11–50 kb, the side with the larger H3K36me2 change loses more 5hmC despite gaining less H3K27me3. Balancing the starting DNA modification levels largely removes the DNA differences while preserving the H3K27me3 contrast.

This suggests that the normal DNA modification state is important when interpreting associations between Polycomb redistribution and DNA chemistry.

That analysis asks a different question from the present comparison. I have not located an equivalent within-gene developmental analysis ranked by normal H3K27me3.

### The comparison I would like to see

Repeat the H3K27ac analysis using normal H3K27me3 as the ranking variable, keeping the same genes and positions wherever possible.

Compare the control developmental trajectories and mutant responses for all four DNA measurements.

It would also be useful to distinguish

- High H3K27ac, low H3K27me3.
- Low H3K27ac, high H3K27me3.
- Low levels of both marks.

This would help establish whether the apparent relationship with developmental methylation loss is specific to active chromatin, associated with a particular histone modification, or largely explained by the initial DNA modification state.

---

## 11. Can normal development tell us which regions have the most turnover?

The P12-to-adult comparison is informative about net chemical maturation.

It cannot directly measure turnover.

Imagine two regions with unchanged methylation levels between P12 and adulthood.

- One continually undergoes methylation and demethylation at equally high rates.
- The other undergoes very little of either process.

Their measured net changes could be identical.

Likewise, a large decrease in 5mC could reflect extensive oxidation, reduced deposition, or both.

The distinction matters for two related hypotheses.

### Establishment

Highly acetylated regions require substantial TET-mediated oxidation during development to establish their mature methylation state.

### Maintenance

Highly acetylated regions require continuous TET-mediated oxidation in mature neurons to maintain their relatively low methylation state against ongoing methylation deposition.

Our existing developmental comparison speaks more directly to establishment. Maintenance remains an interesting possibility that would require additional temporal or kinetic evidence.

---

## 12. Do regions that normally acquire the most 5hmC share accumulate the most excess mutant 5mC?

At the level of the two H3K27ac categories, the answer is yes.

| Measurement | Low K27ac | High K27ac |
|---|---:|---:|
| Normal developmental increase in 5hmC share | +16.13 | +28.26 |
| Normal developmental decrease in 5mC | −10.94 | −19.03 |
| Adult mutant excess of 5mC | +2.08 | +5.40 |
| Attenuation of developmental 5mC loss | +2.61 | +5.47 |

The previously completed [developmental alignment analysis](../../investigations/progression/age.md) provides broader supporting context.

Across 87,611 fixed 25 kb regions, approximately 47% of the repeatable variation in the adult 5hmC share response aligned with the normal developmental difference in the opposite direction.

For 5mC, the corresponding estimate was approximately 41% across 87,779 regions.

For the classified sum of modified CG, it was only approximately 1%.

That last result is important. The normal developmental trajectory appears considerably more informative about the redistribution of chemical identities than about the total amount of modified DNA.

### The specific remaining question

I would like to test the following relationship across individual genomic regions.

$$
X_i = F_{adult,ctrl,i} - F_{P12,ctrl,i}
$$

$$
Y_i = 5mC_{adult,mut,i} - 5mC_{adult,ctrl,i}
$$

Does a greater normal developmental increase in the hydroxymethylated share predict a greater adult mutant excess of 5mC?

A related comparison would use the attenuation of developmental 5mC loss as the outcome.

The analysis should distinguish between-gene and within-gene relationships and evaluate how much predictive information remains after accounting for normal methylation levels, total modification, CpG density and chromatin state.

It is especially important to use independent control pools for defining the normal developmental trajectory and estimating the mutant response. Otherwise, shared adult control measurements and the mathematical relationship between 5mC and 5hmC share can induce an association.

The existing group averages motivate this hypothesis. They do not establish that the relationship holds continuously across individual regions.

---

## 13. What would help distinguish deposition from impaired oxidation?

| Evidence | What it could clarify | Remaining ambiguity |
|---|---|---|
| Normal developmental trajectories | Where the mutant diverges from normal chemical maturation | Net changes cannot establish reaction rates |
| TET expression | Whether reduced transcription is a plausible global explanation | Protein activity and localization may change independently |
| TET occupancy or recruitment | Whether affected regions lose access to TET proteins | Occupancy does not establish catalytic activity |
| DNMT occupancy or recruitment | Whether affected regions acquire more methylation machinery | Recruitment does not establish deposition rate |
| 5fC and 5caC measurements | Whether later oxidation products are altered | Their abundance also depends on downstream processing |
| Additional developmental time points | When methylation and oxidation trajectories diverge | Temporal precedence alone cannot establish causality |
| Direct turnover measurements | Whether methylation deposition or oxidation rates change | Requires additional experimental evidence |
| H3K27me3-stratified comparisons | Whether the phenotype generalizes to other low-methylation environments | Different chromatin environments have different baseline properties |

The existing measurements already constrain the explanation considerably.

In low K27ac regions, the developmental changes are compatible with a redistribution between 5mC and 5hmC with little additional change in total modification.

In high K27ac regions, the explanation must also accommodate a substantial developmental divergence in total modified CG.

---

## Current interpretation

My working hypothesis is that Bap1 deletion interferes with the normal maturation of DNA modification patterns in granule-cell-enriched cerebellar tissue.

Normally highly acetylated regions undergo particularly extensive developmental loss of 5mC and acquisition of 5hmC share. These regions also experience greater relative H2AK119ub accumulation following Bap1 deletion.

In mutants, much of the developmental transition still occurs. However, the decline in methylation is attenuated, leaving an adult excess of 5mC.

The strongest version of the TET hypothesis is that these regions normally depend on substantial iterative oxidation to establish their relatively low methylation state. Disrupting that process could leave more 5mC while partially preserving existing 5hmC through reduced further oxidation.

An alternative is that increased methylation deposition offsets an otherwise continuing developmental loss of methylation.

Both mechanisms could operate together.

**The result I feel most comfortable defending is that the adult 5mC excess emerges alongside an attenuated developmental decline in 5mC, particularly at normally highly acetylated positions.**

The distinction between impaired oxidation and increased deposition remains unresolved.

---

## Data provenance and limitations

The measurements come from the existing evoC analysis of Math1-Cre Bap1 mutant and control mouse cerebellar preparations enriched for granule nuclei.

- Four measured pools of three mice per age and genotype.
- Sixteen measured pools across the four groups.
- The same selected genomic positions evaluated in each group.
- P12 and adult measurements come from separate cohorts and processing series.
- The developmental differences are cross-sectional estimates.
- Age and assay processing are confounded. Genotype-by-age differences could also include genotype-specific processing effects.
- Bulk measurements cannot fully distinguish changes within cells from changes in the composition or maturation of sampled nuclei.
- The highest gene fifth was examined after observing the broader result. Its interpretation is exploratory.

The local H3K27ac contrast is also considerably larger in the highest-ranked genes. Matching genes on their actual high and low acetylation levels substantially attenuates the apparent additional sensitivity of the highest gene fifth.

This supports interpreting the result in terms of local chromatin environments while remaining cautious about assigning a unique mechanism to an entire class of genes.

### Source files

- [Main synthesis](../../SYNTHESIS.md)
- [Scale-dependent H3K27ac analysis](../../investigations/gene_contacts/scale.md)
- [Analysis methods](../../investigations/gene_contacts/scale_methods.md)
- [Per-sample measurements and interaction estimates](../../investigations/gene_contacts/results/fifth_samples.tsv.gz)
- [Chromatin contrasts](../../investigations/gene_contacts/results/scale_fifths_terms.tsv)
- [Developmental alignment](../../investigations/progression/age.md)
- [Polycomb and DNA modification comparisons](../../investigations/polycomb/readouts.md)
- [External TET reference analysis](../../investigations/tet_reference/README.md)

The cohort tables use the existing per-sample output with `gene_rank = ac20`, `local = ac20` and `fifth = 5`. Group means are calculated across the four corresponding pools using the `high_*` and `low_*` quantities. Genotype contrasts and interaction intervals come directly from the existing output.

Source revision `9808fd6f39cc0be3e3842a94d9040d88cec09ec7`.