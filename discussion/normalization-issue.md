Zara, **yes, Opus is right about the normalization effect. But the extent of the damage is quite different depending on which part of the biology we're talking about.**

I went back through the normalization script trace, the actual per-library measurements, the Parmar paper, the reconstructed manuscript analyses, and the subsequent verification work. I think this is a serious issue for the histone paper, particularly the magnitude of H2Aub depletion in heterochromatin. I would still be very comfortable defending the central finding that BAP1 loss redistributes H2Aub toward active chromatin.

And yes, you're remembering something real about the normalization QC.

## 1. Didn't we already check that the normalization worked?

I found the relevant supplementary figure in Parmar et al. 2025.

- **S1C** describes the percentile normalization strategy.
- **S1D–E** show normalized H2AK119ub biological replicates.
- **S1F–G** show a shallowly sequenced and a deeply sequenced H3K27me3 sample before and after normalization, including a scatterplot comparing peak heights.

[Original supplementary figure legend](research/reviews/opus_audit/parmar_method/results/parmar_fulltext_extracted.txt#L342)

I haven't found a genotype-specific H2Aub QQ plot in the synced material, so I can't establish whether we also made one during the BAP1 analysis.

**The problem is that the normalization can pass the published QC beautifully and still introduce this effect.**

Imagine two biological replicates of the same genotype, one sequenced more deeply than the other. Bringing their distributions into agreement is an entirely reasonable thing to do.

Now imagine two genotypes, one of which lacks the enzyme responsible for removing the very histone modification we're measuring. The distribution of that modification is potentially *supposed* to be different.

A QQ plot could help us see how those distributions differ. But even a very convincing QQ plot after normalization wouldn't establish that the 99th percentile was biologically invariant between genotypes.

That's the assumption we needed to establish.

## 2. What actually happened in our data?

Roman normalization takes the 99th percentile of signal and uses it to scale the entire library relative to the reference library.

There is also a discrepancy between the method as described in the paper and the implementation. The Methods describe taking the 99th percentile of authentic local peak maxima. The traced R script takes the 99th percentile across the retained 50 bp bins after masking and removing bins that are zero across all samples.

The relevant lines are literally:

```r
z <- apply(covgf, 2, function(x) quantile(x, .99))
nf <- z/z[1]
```

Then the script divides every score in each track by its normalization factor.

[Archived comparison of the actual R scripts](research/reviews/opus_audit/parmar_method/logs/lab_code_checks.log#L30) · [Detailed reconstruction](research/investigations/ub_composition/lab_trace/README.md#1-per-library-scaling-factors)

Here's the part that convinced me. We have four libraries from May 14, 2025, for which the inputs to this normalization run were still plain RPKM tracks. We can see what the normalization itself did.

| Adult H2AK119ub library | Original p99 | Normalized p99 | Multiplier applied to entire track |
|---|---:|---:|---:|
| Ctrl5 | 13.16 | 8.49 | 0.646 |
| Ctrl6 | 14.86 | 8.49 | 0.571 |
| Mut5 | 15.74 | 8.49 | 0.539 |
| Mut6 | 17.21 | 8.49 | 0.494 |

[Actual quantiles](research/investigations/ub_composition/lab_trace/results/quantiles.tsv) · [Independent before-and-after calculation](research/reviews/opus_audit/parmar_method/verify/logs/rpkm_vs_rnorm_2025.log)

Both mutant libraries had a higher 99th percentile than either control. Consequently, both mutants were scaled down more aggressively.

Look at what that did to the total signal across the genome for those four libraries.

| | Mutant vs control total H2Aub signal |
|---|---:|
| Before Roman normalization | **+2.5%** |
| After Roman normalization | **−12.9%** |

The normalization step itself introduced a −0.235 log₂ shift in that batch.

Across **all six controls and six mutants**, the average date-matched shift relative to equal library totals was **−0.276 log₂, or about 17% lower mutant signal**. It happened in the same direction on all four collection dates.

| Collection date | Mutant offset introduced relative to depth |
|---|---:|
| September 2023 | −0.299 |
| January 2024 | −0.435 |
| July 2024 | −0.170 |
| May 2025 | −0.200 |

[Per-date measurements](research/investigations/ub_composition/lab_trace/results/offset_summary.tsv)

Opus also reconstructed the percentile rule from fragment coverage independently of the final plotted tracks. It predicted a mean downward shift of **0.273 log₂**. The observed shift was **0.276**.

That's very convincing evidence that we understand where the offset comes from.

## 3. Why would the 99th percentile change?

This is the part I find biologically interesting.

**The genomic regions defining the upper tail of the distribution change substantially when you knock out Bap1.**

Opus looked at which genomic regions occupy the top 1% of H2Aub signal in each library.

| Regions contributing to the top 1% | Controls | Mutants |
|---|---:|---:|
| H3K27me3-only domains | 28–39% | 15–21% |
| H2Aub peaks called as gained by DiffBind | 17–25% | 42–54% |

[Underlying per-library fractions](research/investigations/ub_composition/lab_trace/results/threshold_fractions.tsv)

The second row has some circularity because DiffBind used those same libraries to identify gains. The first row uses control-defined chromatin annotations.

We're anchoring our normalization to a part of the distribution whose genomic composition changes dramatically with the perturbation.

And here's an important subtlety. **Even if Cole is completely correct that the Western blot shows unchanged total H2Aub, that would not rescue p99 normalization.**

You can have exactly the same amount of H2Aub per nucleus, redistribute it into taller, more concentrated peaks, and increase the 99th percentile.

For a simplified illustration, suppose total H2Aub is identical between genotypes, but redistribution raises the 99th percentile by 20%.

| Genomic region | Actual control | Actual mutant | Mutant after p99 normalization |
|---|---:|---:|---:|
| Unchanged region | 100 | 100 | 83.3 |
| Gained region | 100 | 150 | 125 |
| Depleted region | 100 | 80 | 66.7 |

Suddenly:

- A completely unchanged region appears to lose 17%.
- A genuine 50% gain looks like a 25% gain.
- A genuine 20% loss looks like a 33% loss.

That is remarkably close to the magnitude of the offset we actually observed.

The [BAP1 manuscript](astra-bap1/astra-sources/research/bap1-paper.md#L114) specifically argues that unchanged total H2Aub establishes that percentile normalization is not confounded by genotype. **I disagree with that argument.** Equality of total abundance and equality of the 99th percentile are separate assumptions.

## 4. How much did this actually break?

Here's my assessment of the histone manuscript.

### 🔴 Figure 1L — the bivalent chromatin depletion result

This is the clearest example of a conclusion that changes.

For H2AK119ub in ChromHMM state 3, the bivalent state:

| Normalization | log₂ mutant/control | Interpretation |
|---|---:|---|
| Roman | −0.222 | 14% decrease |
| Equal-depth | +0.021 | Essentially unchanged |

In the corresponding ±5 kb heatmap windows, **zero of four dates show a decrease on the depth scale**.

I would withdraw the claim of depletion from this particular panel pending resolution. Interestingly, the alternative definition of bivalent regions using overlapping H3K27me3 and H3K4me3 peaks still shows a relative decrease. So the broader biological question remains open.

[Actual ChromHMM results](research/reviews/opus_audit/chromhmm/results/state_genotype_scale.tsv) · [Panel audit](research/reviews/opus_audit/chromhmm/README.md)

### 🟠 Figures 1J and 1M — heterochromatin and gene-body depletion

These are probably the most consequential quantitatively.

Opus reconstructed the Parmar analysis using the same six controls and six mutants, comparing the percentile tracks with those same tracks rescaled to equal totals.

| | Roman normalization | Equal-total normalization |
|---|---:|---:|
| **1J — H3K27me3 regions** | | |
| Significant H2Aub decreases | 9,916 | 4,888 |
| Significant H2Aub increases | 456 | 1,238 |
| Median log₂ fold change | −0.474 | −0.229 |
| **1M — protein-coding genes** | | |
| Significant H2Aub decreases | 11,421 | 5,758 |
| Significant H2Aub increases | 707 | 1,921 |
| Median log₂ fold change | −0.491 | −0.245 |

Adjusted *p* < 0.05, without an additional fold-change threshold.

[1J reconstruction](research/reviews/opus_audit/parmar_method/results/me3late_call_summary.tsv) · [1M reconstruction](research/reviews/opus_audit/parmar_method/results/pcgenes_call_summary.tsv) · [Independent verification](research/reviews/opus_audit/parmar_method/verify/README.md#L37)

**Roughly half of the apparent effect size and half of the significant decreases disappear.** There are still considerably more decreases than increases.

One qualification matters here. The exact notebooks that produced 1J and 1M weren't available. Cole confirmed the replicates and the method, the manuscript describes this normalization path, and the lab scripts support it. These are strong reconstructions, but I wouldn't tell Cole we've established the exact number of incorrect calls in his original figures.

### 🟢 H2Aub accumulation at active regulatory elements

This actually gets **stronger** when we remove the percentile offset.

| Adult H2Aub measurement | Roman | Depth |
|---|---:|---:|
| Control-defined active elements | ~+0.05 | +0.33 |
| DiffBind-gained peaks | +0.44 | +0.71 |
| H3K27me3-only domains | −0.44 | −0.165 |
| Unmarked chromatin | −0.44 | −0.164 |

All values are log₂ mutant/control.

[Opus's final results](research/OPUS_REPORT.md#the-short-version-sorted-by-how-each-claim-survives) · [Underlying investigation](research/investigations/ub_composition/README.md)

Notice those last two rows. They're almost identical.

That means the average relative decrease in H3K27me3-only domains is almost exactly the same as the average relative decrease in unmarked chromatin. There are more nuanced differences after matching starting signal density and genomic context, but the simple story of preferential depletion from Polycomb domains becomes much harder to defend.

Meanwhile, the active-versus-unmarked comparison is **+0.49 log₂**, positive on every collection date. That corresponds to approximately 40% greater relative enrichment at active elements in mutants.

A single normalization factor cancels out of that comparison mathematically.

**The redistribution toward active chromatin is one of the findings I trust most after all of this.**

### 🟠 The other histone marks

Unfortunately, H2AK119ub wasn't the only mark affected.

| Mark | Roman offset relative to depth | Approximate effect on mutant signal |
|---|---:|---:|
| H2AK119ub | −0.276 | −17% |
| H3K27ac | +0.152 | +11% |
| H3K27me3 | +0.236 | +18% |
| H2A.Z | −0.22 | −14% |
| H2A.Zub | −0.29 | −18% |
| H3K36me3 | −0.19 | −12% |
| MeCP2-GST | −0.21 | −14% |

[Cross-mark normalization audit](research/reviews/opus_audit/offset_marks/README.md)

The directions are particularly interesting.

- **H3K27ac loss at active elements** was being attenuated by the normalization.
- **H3K27me3 gain at active elements** was being exaggerated, although the relative regional gain survives the alternative analyses.
- **H3K27ac gain in heterochromatin** is much less convincing as a specific effect. Quite a bit of that increase also occurs in unmarked chromatin. I'd soften the claim that heterochromatin becomes euchromatinized.

[Cross-mark analysis of Figures 4C and 4H](research/reviews/opus_audit/crossmark_diffbind/README.md)

## 5. What about our methylation paper? And everything we did with Astra?

This is where I want to be particularly clear, because the implications are quite different across analyses.

| Analysis | Exposure to this particular problem |
|---|---|
| H2Aub DiffBind differential peaks | **Unaffected by Roman normalization.** Called from BAMs using separate normalization. |
| H3K27ac and H3K27me3 DiffBind peaks | Same distinction. |
| CUT&RUN heatmaps, metagene plots and locus tracks | **Affected** wherever they consume the Roman-normalized bigWigs. |
| ATAC-seq | The audited ATAC tracks did not use Roman normalization. |
| MeCP2-GST differential peaks | **Unaffected by Roman normalization.** The strong excess of gains survives all six tested scales. |
| MeCP2-GST genome-wide gene-body decrease | **Substantially affected.** The median goes from −0.319 to approximately −0.09 to −0.11 log₂, with a batch inclusion difference also contributing. |
| Direct 5mC, 5hmC and total modified cytosine measurements | **Unaffected by Roman normalization.** |
| RNA-seq and Hi-C measurements themselves | **Unaffected by Roman normalization.** |
| Integrative analyses using histone signal | Depends on which tracks, differential calls and comparisons went into each analysis. |

[MeCP2-GST audit](research/reviews/opus_audit/gst_scale/README.md) · [Manuscript-specific assessment](research/synthesis/papers.md)

The main Astra finding about the spatial redistribution of 5hmCG loss within highly acetylated genes doesn't collapse because of this. The chemical measurements themselves are independent of Roman normalization, and the main comparison uses normal acetylation to identify positions and genes. The problem we're discussing is principally how the mutant-versus-control CUT&RUN intensity scale was established.

I also explicitly incorporated Opus's normalization findings into the [final scientific synthesis](research/SYNTHESIS.md#L174). The final interpretation already limits the claims about absolute depletion and transfer of a limiting Polycomb pool.

## 6. Is switching to depth normalization actually the solution?

Here's where I think we have to be careful even with Opus's results.

**We have established that the two scales give materially different answers. We have not established that depth normalization gives the true absolute answer.**

Depth normalization fixes total library signal. Roman normalization fixes the 99th percentile. Both impose an assumption.

If Bap1 loss causes H2Aub to accumulate throughout the genome, then even perfectly depth-normalized data can make unchanged regions appear depleted because they now account for a smaller fraction of a larger biological total.

Opus tested nine retrospective normalization approaches, with 22 variants, and benchmarked them against an independently calibrated Bap1 knockout experiment in mouse embryonic stem cells.

The calibrated experiment showed an H2Aub increase of **+1.43 and +1.72 log₂** in its two comparisons. None of the retrospective methods satisfactorily recovered the calibrated change across the benchmark.

That's also where the alarming **“Roman normalization recovers only 4%”** line comes from, if that came up in your audio summary. That number is about recovering the global increase in the external ESC benchmark. **It does not mean that 96% of our cerebellar data or findings are wrong.**

[Normalization comparison and benchmark](research/reviews/opus_audit/norm_compare/README.md) · [Comparison figure](research/reviews/opus_audit/norm_compare/figures/norm_compare.png)

Cole's point about the nuclei lysing unevenly before the addition of spike-in DNA is also entirely valid. It explains why a conventional late spike-in wouldn't necessarily resolve this.

[What Cole said about the experiment](research/memory/pi_notes.md)

---

## My actual judgment

I would make three changes to how we think about the paper immediately.

1. **Keep the central redistribution finding.** BAP1 loss shifts H2Aub toward active regulatory elements, particularly highly acetylated ones. That survives, and the percentile normalization was actually concealing some of its magnitude.

2. **Reconsider how strongly we claim depletion from repressed regions.** There is evidence for relative losses at particular sites, including Hox. The apparent extent of widespread depletion is substantially inflated relative to depth normalization, and selective depletion from heterochromatin is a considerably more complicated question than the original figures suggest.

3. **Separate redistribution from conservation of the total H2Aub pool.** The latter is a biological hypothesis that needs quantitative evidence of its own. The model in which H2Aub accumulates at active sites because it is being drawn away from Polycomb domains is much less secure than the observation that its relative genomic distribution changes.

The thing I would most like you to take away while you're still listening to the summary is that **the experiment did not fail, and Roman normalization didn't manufacture the entire phenotype.** It substantially changed where zero sits on our mutant-versus-control plots. That has enormous consequences for how many regions we call depleted, how large those decreases appear, and what mechanism we infer from them.

But it cannot manufacture the difference between what happens at active elements and what happens in the rest of the genome through a single multiplicative factor.

And that difference is very much there.

Because I think **there genuinely is a loss of repressive function in heterochromatin**, and the normalization issue is entirely compatible with that.

Actually, going back through the Hi-C results in light of your question, I think I undersold the evidence for the heterochromatic side of the phenotype in my previous answer. There's a particularly important analysis Astra did that directly addresses your objection.

The distinction we need to make is between three things:

1. Does heterochromatin lose its ability to maintain transcriptional repression?
2. Does heterochromatin lose its characteristic three-dimensional organization?
3. Does heterochromatin lose H2Aub molecules in absolute terms?

We have considerable evidence for the first two. The normalization issue makes the third much harder to establish quantitatively.

And these are mechanistically related questions, so I absolutely agree that we should interpret them together.

## 1. The strongest evidence in your favor is actually in the Hi-C analysis

Remember how I said that, averaged across all H3K27me3-only domains, H2Aub decreases almost identically to unmarked chromatin?

Well, what happens if we specifically examine **the strongest Polycomb regions in the genome**, the ones that participate in those long-range interactions?

Astra identified the 430 strongest H3K27me3 windows in the adult control genome, independently of whether they had detectable Hi-C interactions, and compared them with 8,179 less extreme windows.

Then we measured what happened to H2Aub at those regions relative to one another, *within each library*.

| Measurement | Early | Adult |
|---|---:|---:|
| Relative H2Aub enrichment at strongest Polycomb sites | **−13.5%** | **−15.2%** |
| Preferential contacts at ≥3 Mb separation | **−21%** | **−24%** |
| Preferential interchromosomal contacts | **−23%** | **−25%** |

The early histone measurements are P12 and Hi-C is P13.

The H2Aub estimates are −0.210 log₂ [−0.323, −0.097] and −0.238 log₂ [−0.316, −0.160], respectively. The decrease occurs on both early collection dates and **all four adult collection dates**.

**These H2Aub results are invariant to Roman normalization.**

[The exact analysis addressing Polycomb depletion](research/reviews/synthesis_contacts/README.md#does-this-imply-polycomb-depletion) · [Per-date H2Aub measurements](research/reviews/synthesis_contacts/results/ub_by_date.tsv) · [Hi-C figure](research/reviews/synthesis_contacts/figures/preference.pdf)

That is a pretty compelling convergence of evidence.

The regions that normally have the most extreme Polycomb character are losing relative H2Aub enrichment, and that same class of regions is losing its preferential physical association with one another.

We see both changes early, and both persist into adulthood.

I would take that very seriously.

## 2. Why doesn't that contradict what Opus found?

Because we're averaging over very different populations of genomic regions.

Imagine that heterochromatin contains two populations:

- A relatively small number of exceptionally strong Polycomb domains that are important for maintaining higher-order nuclear organization.
- A much larger number of ordinary H3K27me3-marked regions that have relatively modest Polycomb enrichment.

If BAP1 loss disproportionately affects the first population, averaging over the entirety of heterochromatin could easily obscure the biologically important effect.

Here's an illustrative example.

| Region class | Control H2Aub | Mutant H2Aub | Change |
|---|---:|---:|---:|
| Strong Polycomb domains | 100 | 75 | −25% |
| Ordinary Polycomb domains | 20 | 20 | 0% |
| Other chromatin | 10 | 10 | 0% |

Depending on the relative sizes of those populations, you could obtain a very small average change across heterochromatin while having a substantial effect at the regions most important for its structural organization.

And we actually have additional evidence for this kind of heterogeneity.

When Opus compared H3K27me3 regions with unmarked regions **matched for their starting H2Aub density**, H3K27me3 regions lost an additional **0.28–0.41 log₂** of H2Aub relative to those comparators.

That's approximately 18–25% less relative signal.

When compared with their immediate ±250 kb surroundings, however, the average domain result goes in the other direction. That tells us the spatial scale and the choice of comparator matter substantially.

[Opus's comparator analysis, finding 7](research/OPUS_REPORT.md#b-sign-or-size-depends-on-the-scale-or-comparator)

So I would be very reluctant to conclude from the genome-wide class average that heterochromatin is unaffected.

**The strongest Polycomb regions appear to behave differently from heterochromatin as a whole.**

## 3. And you're right about the transcriptional evidence

Take *Iqsec3*, the example from Figures 5F and 5G of the histone paper.

The lab describes it as a normally repressed gene that loses H2Aub and H3K27me3, gains H3K27ac, and becomes overexpressed following Bap1 deletion.

I went back to Astra's RNA-seq reanalysis for that specific gene.

| Age | RNA log₂ fold change | Fold increase | Adjusted *p* |
|---|---:|---:|---:|
| P12 | +0.513 | 1.43× | 3.0 × 10⁻⁶ |
| Adult | +1.303 | 2.47× | 4.8 × 10⁻⁴⁶ |

[Early RNA measurements](research/investigations/rna/tables/salmon_p12_all_import_adjusted_genes.tsv) · [Adult RNA measurements](research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv) · [Original manuscript interpretation](research/notebookLM/v2/BAP1%20Paper%20-%20Part%2002.md#L30)

That is a very convincing transcriptional phenotype. It gets substantially larger with development. Roman normalization cannot account for the RNA-seq result.

Now consider something interesting about the normalization offsets for the three relevant histone marks.

| Mark | Reported change at *Iqsec3* | Effect of Roman normalization |
|---|---|---|
| H2Aub | Decrease | Exaggerates a decrease |
| H3K27me3 | Decrease | **Attenuates** a decrease |
| H3K27ac | Increase | Exaggerates an increase |

The H3K27me3 observation is particularly interesting to me. The percentile normalization shifts mutant H3K27me3 **upward** relative to depth. Consequently, a genuine decrease observed on the percentile scale could actually be larger on the depth scale.

I haven't reconstructed the individual histone measurements at *Iqsec3* here, so that's a statement about the direction of the normalization effect, conditional on those plotted tracks being used.

But the point is that the combination of chromatin changes at this locus cannot all be explained away by the respective normalization offsets. And the RNA is independently changing in exactly the direction you'd expect from loss of repression.

There's also a broader statistical point. If we observe an association across genes between the magnitude of H2Aub depletion and transcriptional upregulation, a common additive offset to every gene's log₂ fold change **cannot manufacture that correlation**.

Mathematically,

\[
\operatorname{cor}(\Delta \mathrm{H2Aub}-0.276,\ \Delta \mathrm{RNA})
=
\operatorname{cor}(\Delta \mathrm{H2Aub},\ \Delta \mathrm{RNA})
\]

provided we're comparing the same genes, using the same weighting and a common log-scale offset.

It can absolutely change how many genes we classify as depleted. It can change the mean across the upregulated gene set. It cannot, by itself, create a continuous correlation across a fixed set of genes.

That distinction also applies to correlations with Hi-C changes.

## 4. I think the Hi-C phenotype is telling us something more interesting than simple depletion

There's another detail from Astra's investigation that I keep coming back to.

The strongest Polycomb regions lose their preferential long-range associations, but their average compartment shifts are almost indistinguishable from those of the less extreme comparison regions.

| Adult measurement | Strongest Polycomb windows | Comparison windows |
|---|---:|---:|
| Mean PC1 change toward A | +0.119 | +0.123 |

Despite that nearly identical average compartment shift, the ratio of their interchromosomal contact preferences falls by **22%** [13%, 31%].

[Chromatin and compartment measurements](research/reviews/synthesis_contacts/results/marks.tsv) · [Contact contrasts](research/reviews/synthesis_contacts/results/contrasts.tsv)

So there appears to be something particularly vulnerable about the ability of these strong Polycomb regions to associate with one another over long distances, beyond a general shift toward a more active compartment.

And there's an even stranger observation.

When Astra defined the strongest sites using P12 H3K27me3 and measured their H3K27me3 enrichment in adulthood, avoiding selection on the same measurement, the relative adult H3K27me3 change was only **+0.006 log₂** [−0.244, +0.255].

Meanwhile, that population still showed approximately 23% deficits in distant and interchromosomal contact preference.

That confidence interval leaves room for a meaningful histone change. But the point estimate is essentially zero.

**We may be looking at a failure of Polycomb-mediated genome organization that is disproportionate to the change in the abundance of individual Polycomb-associated histone marks.**

That would be a biologically fascinating phenotype.

## 5. Here's the model I would currently favor

I think we've been treating the abundance of a histone modification and the functionality of a repressive chromatin domain as somewhat interchangeable.

I'm increasingly interested in separating them.

Consider the following potential sequence of events.

```text
                       Loss of BAP1
                            │
                            ▼
             Reduced removal of H2AK119ub
                            │
                            ▼
           Accumulation at active regulatory sites
                            │
              ┌─────────────┴─────────────┐
              ▼                           ▼
     Active chromatin              Polycomb chromatin
              │                           │
     Increased H2Aub              Reduced relative enrichment
     Reduced acetylation          at strongest Polycomb sites
     Regional H3K27me3 gains              │
              │                   Weaker preferential
              │                   long-range associations
              │                           │
              ▼                           ▼
     Reduced expression           Reduced stability of
     of neuronal genes            transcriptional repression
                                          │
                                          ▼
                                  Derepression of some
                                  normally repressed genes
```

The arrows in this diagram are my proposed mechanistic interpretation. The existing measurements establish several of the individual observations, but they don't establish all the causal connections between them.

In particular, I can imagine at least three explanations for the heterochromatic side.

### A. Genuine depletion of Polycomb machinery from its normal targets

This is closest to what I understand the lab's existing model to be.

The ectopic accumulation of H2Aub creates new opportunities for Polycomb-associated proteins to bind throughout active chromatin. If some component of the system is limiting, that could reduce its availability at canonical Polycomb targets, impairing repression and long-range organization.

The observed RING1B gains at H2Aub-gained sites support part of this model. The evidence for compensatory RING1B losses at canonical targets is considerably weaker after the audit.

I still consider this plausible. I just wouldn't claim that we've demonstrated a limiting pool.

### B. Loss of spatial specificity without substantial absolute depletion

This is the possibility I'm becoming particularly interested in.

Suppose you maintain approximately the same amount of H2Aub at canonical Polycomb domains, while allowing it to accumulate throughout normally active chromatin.

The absolute amount of the mark at the canonical domains could remain unchanged, but its ability to distinguish those domains from the rest of the genome would diminish.

For a hypothetical protein that recognizes H2Aub, the relative specificity of its binding landscape has changed.

| | Canonical Polycomb domain | Active region | Enrichment ratio |
|---|---:|---:|---:|
| Control | 100 | 10 | 10× |
| Mutant | 100 | 40 | 2.5× |

The canonical domain has lost **zero** H2Aub molecules.

Its enrichment relative to active chromatin has nevertheless fallen by **75%**.

If preferential interactions between Polycomb regions depend on the selective concentration of interacting proteins at those sites, this could plausibly compromise their organization even without substantial depletion of the modification itself.

This is a way in which the lab's **blurring hypothesis** could be fundamentally correct even if the original quantitative interpretation of the CUT&RUN data needs revision.

It also makes the Hi-C data especially valuable. They give us a functional readout of spatial organization that CUT&RUN alone cannot provide.

### C. An altered developmental or cellular state

We also need to take seriously the possibility that Bap1 deletion changes the distribution of neuronal maturation states, which in turn affects histone modifications, gene expression and genome folding together.

That could generate remarkably coherent associations across assays without requiring one of those molecular changes to drive the others.

Astra found evidence of altered relative granule-lineage RNA contributions and some developmental marker changes, although a simple global developmental delay explains surprisingly little of the transcriptome-wide response.

[Cell identity analysis](research/investigations/rna/COMPOSITION.md) · [Developmental alignment](research/investigations/rna/DEVELOPMENTAL_ALIGNMENT.md)

I don't find a generic maturation delay particularly satisfying as a complete explanation, but bulk tissue makes it difficult to exclude more specific changes in neuronal state.

## 6. There is one analysis I really want to distinguish from what we've already done

What I would most like to know now is:

**Among normally repressed genes, are the ones that lose the most preferential Polycomb contacts also the ones most likely to become transcriptionally derepressed?**

And within that population, does the association persist after accounting for local changes in H2Aub, H3K27me3 and H3K27ac?

That's a more specific question than demonstrating that:

- Strong Polycomb domains lose contacts on average.
- Strong Polycomb domains lose relative H2Aub enrichment on average.
- Normally repressed genes can become upregulated.

All three can be true without necessarily occurring at the same individual loci. The existing analysis I checked establishes convergence at the level of the genomic class. I haven't established a gene-by-gene relationship between all three measurements from those results.

There is also a useful counterexample already in our data. The Hox clusters exhibit substantial relative H2Aub loss in adults, averaging −0.63 log₂, yet we don't detect convincing Hox derepression. Only two of the 39 Hox genes had sufficient expression to enter the adult RNA model, so this is a limited observation, but it cautions against assuming that loss of H2Aub is sufficient to activate a gene.

[Hox chromatin results](research/OPUS_REPORT.md#L135) · [RNA detection caveat](research/reviews/opus_factcheck/README.md#L97)

It may be that losing Polycomb organization makes genes *permissive* to activation, while the presence of appropriate transcription factors and accessible regulatory elements determines which genes actually turn on.

---

## Where I've changed my mind

Your question makes me reconsider the emphasis of my previous answer.

I was concentrating on whether the observed CUT&RUN depletion could be quantitatively trusted, and I think I gave too much weight to the average across all H3K27me3 domains when assessing the biological consequences.

**I now think the strongest defensible version of the lab's model is that BAP1 maintains the spatial specificity and functional organization of Polycomb repression.** Its loss permits H2Aub accumulation at active elements, reduces the relative distinction of canonical Polycomb targets, compromises preferential long-range associations among those targets, and is accompanied by inappropriate expression of some normally repressed genes.

I would still be cautious about claiming that the molecular mechanism is physical transfer of a fixed pool of PRC1 from heterochromatin into euchromatin. That's a more specific claim than the evidence establishes.

But I don't think the normalization issue invalidates the heterochromatic phenotype. In fact, the combination of **normalization-independent relative H2Aub depletion at the strongest Polycomb sites, substantial Hi-C disruption at those same sites, and independent transcriptional evidence of derepression** makes me considerably more confident that there's real biology on that side of the story.

The question has shifted for me from *whether heterochromatic repression is compromised* to *what exactly BAP1 is maintaining that allows these regions to function as a coherent repressive system*.
