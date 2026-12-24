<!-- discussion/methylation-model/README.md -->
# Why is there more 5mCG in adult Bap1 mutants?

**In highly acetylated parts of active genes, mutant tissue shows a smaller developmental drop in 5mCG.** BAP1 loss could change where DNMT3A1 binds, whether it methylates nearby DNA, and how much of that 5mC undergoes oxidation. Our strongest evidence for separating those steps comes from regulatory centers where very similar H2AK119ub gains accompany opposite DNA changes.

[Working model for a slide](BAP1-working-model.pdf) · [Detailed figure](BAP1-methylation.pdf) · [Editable model](BAP1-working-model.svg) · [Editable figure](BAP1-methylation.svg)

## Why do the two classes of centers diverge?

[Side-by-side figure](BAP1-WT-vs-KO.pdf) · [High-resolution PNG](BAP1-WT-vs-KO.png) · [Editable SVG](BAP1-WT-vs-KO.svg) · [Original discussion, verbatim](../methylation-phenotype.md)

![Control and Bap1 knockout at H3K4me3 and RING1B gain sites and H3K27ac loss sites](BAP1-WT-vs-KO.png)

Read each row from WT to KO. WT denotes the study controls. The row names describe the adult KO chromatin response at the same coordinates. Across rows, **the KO drawings deliberately show the same proposed DNMT3A1 contact with ubiquitin**. The open question is what the enzyme can do once it gets there.

**A. H3K4me3 and RING1B gain.** DNMT3A's ADD domain can recognize an H3 tail with unmethylated lysine 4 (H3K4me0). Trimethylation at that residue could interfere with productive engagement while the UDR still contacts a ubiquitinated nucleosome. A factor occupying the center could also shield individual CpGs even as the region becomes more accessible by ATAC. The opposite order is plausible. A shortage of modified CpGs could favor recruitment of proteins associated with H3K4me3 and RING1B. [ADD recognition](../astra-interpretation.md) · [Substrate competition and feedback](../../reviews/synthesis_mechanism/evidence.md)

**B. H3K27ac loss.** Control sites in this class have more H3K27ac and H3K36me2 than the sites in A. Losing bound factors could expose DNA to a docked enzyme. H3K36me2 recognition by PWWP could favor catalysis. The drawing refers to pre-existing H3K36me2. Its mean relative signal falls by 0.27 log₂ in B, and the timing of its acquisition is unknown. The sketch also leaves room for changes in oxidation or removal. TET is drawn once to illustrate the reaction, with no claim that it disappears from KO tissue. [Chromatin profiles](../../investigations/discordance/context.md) · [Oxidation and removal](../5hmc-k27ac.md)

**The bars are measurements.** At both classes, adult KO tissue has more total modified CG than the corresponding P12 KO cohort. The difference from WT at the adult center is negative in A and positive in B. In both classes 5hmCG is lower in the adult KO. The opposite directions come mostly from 5mCG. Small discrepancies between the printed components and the total reflect rounding and unresolved modified calls.

| Total modified CG at the 500 bp center | P12 WT | P12 KO | Adult WT | Adult KO | Adult KO − WT, points |
|---|---:|---:|---:|---:|---:|
| A · H3K4me3 and RING1B gain | 29.88% | 29.99% | 63.63% | 56.11% | −7.52 |
| B · H3K27ac loss | 29.50% | 32.48% | 64.25% | 71.54% | +7.29 |

The [matched table](../../investigations/discordance/results/matched_summary.tsv) uses `comparison = raw_U`, `mask = windows`, `group = KR` or `Ac`, and `zone = core` or `outer`. The bars use `P12` and `adult` columns for M, H and T, with `_c` for controls and `_m` for mutants. In the [plot table](../../synthesis/data/position.tsv), panel A's `pool_lo` and `pool_hi` give nominal 95% ranges of −8.10 to −6.95 and +5.94 to +8.64 points for the adult centers. The separate ages and bulk assays leave cell composition and molecular order unresolved. These are different intervals from the chromosome jackknife ranges in the detailed figure below.

## Where could BAP1 affect methylation?

![Proposed routes from BAP1 loss to altered deposition and oxidation, with two adult comparisons](BAP1-working-model.png)

Solid arrows show established reactions. Dashed arrows show my interpretation of possible changes in mutant cerebellum. The two proposed routes can operate together. Neither enzyme occupancy nor reaction rates were measured here. The domain shapes illustrate possible contacts, and the number of symbols on DNA carries no quantitative meaning.

## Which observations does the model need to explain?

The [original lab model](../../astra-bap1/CONTEXT.md#dnmt3a-and-h2ak119ub) predicts a connection between H2AK119ub and DNA methylation. The [synthesis](../../SYNTHESIS.md) emphasizes the developmental pattern within genes. The [closing review](../../FABLE_FINAL.md) makes a useful distinction between **how much CG is modified** and **what fraction of the classified modifications is 5hmCG**. I kept both questions in the figure because they lead to different mechanistic predictions.

![Detailed molecular schematic, regional correlations, matched regulatory centers and developmental comparison](BAP1-methylation.png)

### A–C. Binding and productive methylation

PRC1 adds ubiquitin to H2A lysine 119. BAP1, the catalytic component of PR-DUB, removes it. The strongest inference after deletion is a **relative** shift toward normally active elements. At sites selected for adult H2AK119ub gain and H3K27ac loss, P12 already shows about 45% and 34% of the corresponding held-out adult changes. The data cannot establish a genome-wide absolute increase or a transfer from a fixed pool. [Original mechanism](../../astra-bap1/astra-sources/research/Methylation-Paper.md) · [Normalization audit](../../OPUS_REPORT.md) · [Held-out dates](../../investigations/temporal_order/results/heldout_summary.tsv)

* **Direct recognition.** DNMT3A1 can engage a ubiquitinated nucleosome through its N-terminal ubiquitin-dependent recruitment region (UDR). The PWWP domain recognizes H3K36me2. In a competition assay, H3K36me2 favored methylation of nearby DNA, H3K4me3 disfavored it, and H2AK119ub alone conferred little preference. This distinction comes from reconstituted substrates. The drawing leaves the arrangement of these marks in individual neurons open. [Primary-study comparisons](../../reviews/synthesis_mechanism/evidence.md) · [Why H3K36me2 abundance and change give different answers](../../investigations/contacts/k36.md)
* **Activity and access.** Reduced transcription or loss of bound factors could expose DNA to a methyltransferase. In a separate comparison of adult control acetylation peaks, a larger acetylation loss alone went with **+3.45 points** of total modification at the accessible center. A larger ubiquitin gain alone went with **−0.33** there and **+1.17** at 1–2 kb, each relative to the smaller-response group. Local activity differences explain part of the flanking association. [Four-group comparison](../../investigations/discordance/README.md) · [Measurement limits](../../investigations/discordance/precision.md)

### D. Why 5hmCG alone cannot tell us the TET rate

TET enzymes both produce 5hmC and oxidize it further. Less first-step oxidation could leave more 5mC. Less onward oxidation could preserve some 5hmC despite lower production. Either 5fC or 5caC can enter TDG-mediated base excision repair. Additional deposition could also replace 5mC during a period of net decline. Adult *Tet1*, *Tet2* and *Tet3* RNA estimates are +0.146, +0.053 and +0.005 log₂, all adjusted *P* ≥ .15. A general fall in their transcripts is a poor explanation. [Oxidation and repair](../5hmc-k27ac.md#6-what-could-tet-activity-explain) · [RNA contrasts](../../investigations/rna/REPORT.md)

Across 3,171 nonoverlapping genes ≥50 kb, the mean changes are **+1.16 points 5mCG, −1.15 points 5hmCG and +0.01 points total**. That near cancellation applies to the mean. It cannot show that the same cytosines changed form. Total includes rare unresolved modified calls. The share uses only classified calls. [Decomposition](../../investigations/discordance/chemistry.md) · [Table, `genes / long_clear`](../../investigations/discordance/results/composition.tsv)

At 25 kb, the change in total tracks relative H2AK119ub and protected CAC more closely than the share does. The share tracks Hi-C compartment change more closely. PC1 increases toward compartment A. The correlations describe geography. They cannot place folding upstream of oxidation. EM-seq combines 5mC and 5hmC at the first C of CAC. Its association with recombinant MeCP2-GST supports a possible reader response, while endogenous MeCP2 occupancy and downstream deacetylation remain unmeasured. [Spearman correlations, `25kb`](../../investigations/discordance/results/map_rho.tsv) · [Regional methods](../../investigations/discordance/regional.md) · [CAC and MeCP2-GST](../cac.md)

### E. Why the focal deficit matters

These selected 500 bp windows normally gain at least 20 points of modification. After weighting, both classes show a mean relative H2AK119ub gain of +0.754 log₂ in the central kilobase. For each assignment, the DNA comparison uses control pools held out of window selection and calibration. The analysis averages 561 H3K4me3/RING1B-gain and 1,531 H3K27ac-loss windows per assignment. [Selection and weights](../../investigations/discordance/cores.md) · [Chromatin measurements](../../investigations/discordance/context.md)

| Adult mutant − control, percentage points | H3K4me3 / RING1B gain | H3K27ac loss |
|---|---:|---:|
| 5mCG at center | −5.26 | +8.75 |
| 5hmCG at center | −2.24 | −1.46 |
| Total at center | −7.52 | +7.29 |
| Total 3–12.5 kb away | +1.24 | +2.88 |

The 14.81-point separation at the center comes almost entirely from 5mCG. A bound transcription factor (TF?) could shield the center. The reverse order is plausible too. Persistent unmodified CpGs could favor machinery associated with H3K4me3 and RING1B. Both classes gain H3K27me3, and an adult focal H3K36me2 deficit was absent. Additional matching on mutant chromatin can put both groups below control. [Matched means, `raw_U / windows`](../../investigations/discordance/results/matched_summary.tsv) · [Plot and jackknife inputs, panel A](../../synthesis/data/position.tsv) · [Interval calculation](../../investigations/discordance/code/estimate.py) · [Feedback evidence](../../literature/acquisition.md)

### F. How the adult excess develops

The reference is normal granule-cell H3K27ac near P20. Of 2,922 eligible genes, 584 rank in the highest fifth. Within those genes the two local fifths each contain 2,441 intervals, with equal weight per gene. This analysis asks about **normal acetylation level**. Panel E selected on **mutant chromatin change**. The two sets of loci have different definitions.

At high positions, control 5mCG goes from 53.77% to 34.74% and mutant 5mCG from 53.70% to 40.14%. The difference between the declines is **5.47 points** (nominal 95% interval 4.51–6.43 across pools). The adult 5hmCG deficit is smaller at high than low positions by **1.79 points** (1.55–2.03). Extra total modification offsets part of the falling share. The top gene fifth was examined after seeing the broader pattern. Matching local acetylation levels weakens the case for a special gene class. [Cohort means](../5hmc-k27ac.md) · [Pool values, `ac20 / ac20 / 5 / high_M`](../../investigations/gene_contacts/results/fifth_samples.tsv.gz) · [Other measures, `ac20 / ac20 / equal / 5`](../../investigations/gene_contacts/results/scale_fifths_terms.tsv) · [Independent reconstruction](../../reviews/synthesis_scale_check/top_summary.tsv) · [Analysis and qualifications](../../investigations/gene_contacts/scale.md)

## What would change the interpretation?

The decisive observation would be **where DNMT3A1 binds during maturation in comparable granule-cell states**. If occupancy rises in both matched classes while only one gains modified DNA, the difference must involve more than arrival of the enzyme. If selectively disrupting ubiquitin recognition attenuates both occupancy and the excess despite persistent activity loss, the direct route gains support. A full *Dnmt3a* knockout can suppress either route by removing the writer and much of the substrate for oxidation. [Experiment discussion](../DNTM3A1-experiment.md) · [Competing predictions](../../reviews/synthesis_mechanism/README.md)

Each evoC group contains four pools of three mice. The two adult DNA chemistries share all 24 mice. P12 and adult cohorts differ in animals and processing. A common shift among the tested normal ages falls short of the focal contrast, but maturation, cell mixture, recombination and Cre effects remain plausible contributors. The plotted chromosome intervals measure sensitivity to genomic sampling. They cannot substitute for biological replication. [Sample crosswalk](../../investigations/cohorts/README.md) · [Normal age comparison](../../reviews/synthesis_maturation/README.md) · [Limits on genotype inference](../../reviews/opus_audit/genotype_sweep_dna_hic_rna/README.md)
