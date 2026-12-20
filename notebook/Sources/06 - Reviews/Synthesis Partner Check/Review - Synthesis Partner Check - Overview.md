<!-- research/reviews/synthesis_partner_check/README.md -->
# A gene-associated DNA response survives disagreement with Hi-C

**The adult change in the 5hmCG share tracks the gene that contains the focal sequence even when a different gene has more contacts with it.** The change in total modified CG is less similar along a gene. Contact preference helps distinguish where that similarity is stronger. The evidence for an association with contact preference survives some within-gene controls and weakens under others.

[Primary question](../../investigations/gene_contacts/plan.md) · [Review plan](plan.md) · [Methods, audit and replay](methods.md) · [Portable checks](logs/portable.log) · [Proposed register entry](register.md)

I used adult Bap1 mutant minus control DNA changes in 5 kb mouse cerebellar intervals. A control Hi-C measurement at P13 compares contacts from a focal bin to two bins the same distance away in opposite directions. One partner belongs to the same annotated gene. The other belongs to a different gene. The two DNA batches supply the focal and partner measurements separately, with two pools per genotype in each batch. I exchanged the batches and averaged the two rank correlations. Each set of intervals has the same center-to-partner distances on both sides.

The **same-gene advantage** is the rank correlation with the same gene minus the correlation with the other gene. A positive result favors gene membership. A negative result means that the other gene carries more of the same regional response. A change in correlation need not mean that one partner is closer at most individual sites.

## What if the same gene pair supports either contact choice?

In the [original comparison](../../investigations/gene_contacts/results/estimates.tsv.gz), the two directions can occur in different neighborhoods. I retained pairs of genes containing positions that favor *both* contact choices at the same linear separation. I gave each focal gene equal weight, then required the two sets of triples to have equal mass in every combination of the two gene identities and separation. The focal **position** can differ within a gene. A change of position can include a change in local chromatin, expression, distance from the transcription start or proximity to a domain boundary.

Using any contact advantage gives 1,348 focal genes in both arms. Requiring greater than 1.5-fold enrichment for **each** choice leaves 237 focal genes. The latter provide 8,817 and 6,457 triples, respectively. In adult control maps, the same-gene partner remains favored in 91.9% of weighted positions selected for it at P13, and in 21.5% of positions selected for the other gene. Their common mean separation is 165.3 kb.

| Required P13 preference | DNA measurement | Hi-C favors same gene | Hi-C favors other gene | Difference [95% genomic interval] |
|---|---|---:|---:|---:|
| Any, 1,348 genes | 5hmCG share | +.305 | +.279 | +.026 [−.018, +.070] |
| Any | Total modified CG | +.080 | +.009 | +.071 [+.023, +.119] |
| >1.5-fold, 237 genes | 5hmCG share | +.346 | +.282 | +.064 [−.036, +.164] |
| >1.5-fold | Total modified CG | +.133 | −.074 | +.207 [+.061, +.353] |
| >1.5-fold | 5hmCG among all CGs | +.291 | +.303 | −.012 [−.163, +.138] |

[Exact reranking](results/exact.tsv) · [Counts, separation and replication of contact choices](results/paired_support.tsv) · [Alternative measurements and all comparisons](results/paired.tsv.gz). The estimates in both middle columns are same-gene advantages. Intervals use leave-one-chromosome-out ranks with observed DNA and Hi-C libraries fixed.

**Which contrast is better supported?** In the strong discordant group, the advantage for the 5hmCG share exceeds the advantage for total CG by **+.356 [.189, .523]**. When the two gene assignments agree with Hi-C the difference between measurements is +.212 [.063, .362]. I also compared the change in the two advantages directly. That difference is −.143 [−.332, +.045], leaving it uncertain whether the *effect of switching the contact choice* is different for the two measurements. Matching on the gene pair without preserving separation gives −.136 [−.225, −.046] for that last contrast in a larger set of 369 genes. The uncertainty and population both change. The data support a stronger relationship of share with gene membership more clearly than a uniquely contact-driven response of total CG.

The result is clearer on correlations than as a site-level predictor. In the 237-gene comparison, the 5hmCG share change is closer in the same gene at 58.9% versus 58.8% of the weighted positions, by P13 contact choice. For total the corresponding frequencies are 49.2% and 47.9%. A comparison of centered covariances scaled by the pooled SD of the two arms gives a difference by contact choice of +.129 [.023, .236] for the share and +.284 [.166, .402] for total. Unlike ranks this comparison gives greater influence to large changes. A precise forecast for an individual bin would go beyond these results.

## Should we trust subtle differences in contact?

I tried holding the central 5 kb bin fixed and requiring the same neighboring gene at two nearby distances no more than 10 kb apart. Among 1,320 focal genes and 11,650 pairs of triples, the measured 5hmCG share advantage is +.308 versus +.281. The difference is +.028 [−.014, +.069]. The same comparison gives +.045 versus +.018 for total and a difference of +.028 [−.013, +.068]. However, the directions chosen at P13 give adult control preference for the same gene at only 61.4% versus 51.3% of these positions. A small difference here could mean that we mostly selected local contact noise. There were too few comparisons of this kind with a 1.5-fold contrast to resolve that question. The [full matching variants](results/paired.tsv.gz) include tests of consistent contact choices at the two ages. Selected age agreement cannot demonstrate replication.

## What if every gene can enter only once?

I drew one comparison per pair without ever reusing a gene, in either role, in a draw. The table gives medians across 128 draws. The numbers in brackets span the 5th and 95th percentiles of draws. They describe selection sensitivity, with the same DNA and Hi-C data throughout.

| Hi-C choice | Median disjoint pairs | 5hmCG share advantage | Total CG advantage |
|---|---:|---:|---:|
| No preference required | 2,221 | +.342 [.320, .379] | +.048 [.016, .078] |
| Other gene | 1,441 | +.245 [.216, .275] | −.005 [−.049, +.037] |
| Other gene >1.5-fold | 598 | +.191 [.145, .241] | −.083 [−.155, −.024] |
| Other gene >2-fold | 350 | +.151 [.106, .228] | −.048 [−.127, .018] |

The 1.5-fold result persists after requiring the entire 15 kb Hi-C footprint inside the corresponding gene, similar numbers of CpGs across all bins, substantial coverage and at least 20% typed modification throughout. The median remaining 325 pairs give +.278 for share and −.100 for total. In the original >1.5-fold draw criterion 5hmCG among **all** CGs gives +.215. The sum of 5mCG and 5hmCG excluding untyped modified observations gives −.088. A ratio alone or untyped calls do not account for this difference.

[Disjoint draws and thresholds](results/draw_summary.tsv) · [Individual results](results/draws.tsv.gz) · [Coordinates of the first draw for each rule](results/first_draw.tsv.gz) · [Restricting without sampling](results/support.tsv)

These observations come from the wider gene grid. In the smaller [gain-peak population](../../investigations/gene_contacts/results/preference.tsv), 193 of 633 eligible peaks have stronger P13 contacts with the other gene and 61 of these exceed 1.5-fold. The same-gene advantage for share is +.127 [−.033, +.287] at those 193 and −.120 [−.382, +.142] in the 61. The evidence from the broad grid cannot establish a similar advantage specifically in gain peaks with conflicting contact data. Cell composition, gene properties, activity and heterogeneous neighborhood changes remain plausible explanations. Associations do not establish a signal transmitted by proximity or transcription.
