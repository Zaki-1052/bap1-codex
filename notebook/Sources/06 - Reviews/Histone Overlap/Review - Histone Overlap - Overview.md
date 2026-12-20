<!-- reviews/histone_overlap/README.md -->
# Histone manuscript audit of Figures 4M and S1G

**The lab runs that most closely match the Methods used the wrong randomization space.** Retire their permutation P values and z-scores. I could reproduce all 100 archived null means from the implementation error. The supplied Cell Reports draft has conflicting legends and no embedded scientific figures. Earlier analyses used other backgrounds. I cannot tell which version went into the submission. [Version evidence](versions.md) · [Methods](methods.md) · [Reproduction](reproduce.md)

## Figure 4M. Accessibility and histone changes

**The associations with H3K27ac and H3K27me3 persist. “Equally often” for H2AK119ub needs a denominator.** The [adult figure](figures/adult.pdf) shows two different questions.

* Among 9,038 tested regions with increased ATAC, 2,126 overlap H2AK119ub gains and 532 overlap losses. These frequencies are 23.52% and 5.89%, a difference of 17.64 points [12.65,22.80]. Relative to the 65,113 remaining tested ATAC regions, however, the two log₂ odds ratios are similar, +0.72 and +0.75. Their direct difference is −0.03 [−0.22,+0.17]. The underlying overlaps among comparison peaks are 10,248 and 2,335.
* Reverse the question and require paired, tested peaks. Among 9,947 H2AK119ub gains and 2,093 losses paired to ATAC regions, ATAC increases at 1,846 and 395 respectively. The difference is **−0.31 points** [−2.28,+1.72]. ATAC decreases at 1,030 and 107, a difference of **+5.24 points** [3.68,6.75]. A 401 bp summit definition gives +3.63 points [1.46,5.95] for ATAC increases and +5.11 [3.38,6.85] for decreases. The support changes. Avoid claims of equivalence across definitions.
* Among H2AK119ub gains, 3,161/16,415 overlap H3K27ac losses versus 937/24,233 others, log₂ OR +2.57 [2.39,2.75]. H3K27me3 gains occur at 1,005/16,415 versus 581/24,233, +1.41 [1.17,1.62]. H2AK119ub losses more often overlap H3K27ac gains (405/5,003 versus 1,008/35,645, +1.60 [1.34,1.82]) and H3K27me3 losses (731/5,003 versus 1,745/35,645, +1.73 [1.51,1.96]).

The comparison uses FDR-defined peak changes. It cannot establish absence of a normalized signal shift or determine how reader complexes influence accessibility. [Counts and effects](comparisons/effects.tsv) · [Direct differences](comparisons/direct.tsv) · [ATAC rates](comparisons/ATAC_rates.tsv) · [Within-query probabilities](comparisons/paired_difference.tsv)

## Figure S1G. H2AK119ub in controls during development and in mutants

**Both directions recur among regions tested in both comparisons. The apparent relationship with developmental losses changes sign when the denominator changes.** Just 4,893/12,969 developmental losses overlap an adult genotype test, compared with 11,083/12,223 developmental gains. [Developmental figure](figures/development.pdf) · [Eligibility](comparisons/support.tsv)

| Developmental query and same-direction adult genotype call | Query | Remaining tested rows | log₂ odds ratio [95% chromosome range] |
|---|---:|---:|---:|
| Gain, all developmental peaks | 4,551/12,223 | 5,436/28,060 | +1.30 [1.11,1.51] |
| Gain, reciprocal overlap | 4,169/10,190 | 4,889/15,962 | +0.65 [0.45,0.85] |
| Loss, all developmental peaks | 968/12,969 | 3,065/27,314 | −0.65 [−0.94,−0.38] |
| Loss, reciprocal overlap | 883/4,583 | 2,641/21,569 | +0.77 [0.47,1.05] |

The all-peak rows quantify overlap with a list. They treat every missing target opportunity as a miss. Reciprocal overlap selects two peaks that maximize shared bases in both directions. It makes the two lists comparable at 26,152 pairs. The direct difference between the gain and loss log₂ odds ratios is −0.13 [−0.42,+0.19]. Requiring reciprocal overlap of 401 bp summit windows gives +0.60 [0.39,0.82] for gains and +0.76 [0.44,1.05] for losses.

**The association depends on chromatin context.** Among pairs with adult control H3K27ac but no control H3K27me3 at the developmental region, 1,664/2,882 developmental gains overlap adult gains versus 1,131/2,419 other pairs, log₂ OR +0.64 [0.37,0.91]. Of the 883 same-direction losses, 721 occur in the converse H3K27me3-only group. Within this group the corresponding comparison is 721/2,703 versus 1,466/4,901, −0.23 [−0.59,+0.10]. Composition can explain part of the pooled association. The median adult genotype Fold among *all* paired developmental losses is slightly positive (+0.073), and 2,591/4,583 estimates are positive. Enrichment of a minority of significant losses does not imply a typical loss. [Context](comparisons/paired_context.tsv) · [Fold distributions](comparisons/continuous.tsv)

Starting from the adult genotype calls instead also matters. Developmental gains overlap 4,258/16,415 adult gains and 6,193/24,233 others, log₂ OR +0.03 [−0.18,+0.26]. Developmental losses overlap 948/5,003 adult losses and 3,855/35,645 others, +0.95 [0.64,1.25]. Restrict the developmental conclusion to tested, overlapping regions and distinguish it from a genome-wide claim. These overlap estimates are separate from the primary investigator’s direct adult fragment comparison on the developmental grid.

For the P12 genotype comparison there are 26,362 reciprocal pairs. Same-direction gains occur at 682/6,498 versus 1,022/19,864, +1.11 [0.89,1.32]. Losses are rare, 102/9,438 versus 119/16,924, +0.63 [0.02,1.24]. Young and adult peak opportunities differ. This is not a direct genotype-by-age test.

**Limits.** The [library checks](methods.md#controls) argue against reuse of control sequencing libraries in these data. Independent animal identity is unresolved. The brackets describe variation over chromosomes conditional on the measured calls, without simultaneous coverage for the exploratory comparisons. These results neither establish the modification's absolute abundance nor identify a biochemical mechanism.

### Proposed entries for the central index

* **Histone overlap audit, 4M.** Wrong spatial null in the matching workflow. Accessibility and active-mark associations survive. Similar ATAC gain frequencies apply to one paired comparison and change under the summit definition. No demonstrated equivalence.
* **Histone overlap audit, S1G.** Wrong spatial null in the matching workflow. Both gain and loss calls recur among matched tested regions, with strong dependence on eligibility and chromatin context. The broad loss claim requires qualification. Final artwork provenance remains unresolved.

Reviewer thread `01a28cd4-96d7-7121-8848-c46d8c7206e1` for primary Astra, December 19 2026. I changed no lab source or shared manuscript.
