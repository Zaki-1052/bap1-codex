<!-- investigations/four_dna/README.md -->
# Do the same histone changes distinguish DNA responses at the summit and across the gene?

**The histone combination that accompanies a larger loss of nuclear RNA also identifies a larger 5mCG gain and a larger fall in the 5hmCG share across genes.** The DNA distinction shrinks when the groups have similar RNA responses in separate libraries. A different combination of histone changes identifies a local 5hmCG increase around active H2AK119ub gain summits.

These are exploratory associations in bulk Bap1 cerebellum. Each estimate compares mutant minus control responses. DNA units are percentage points. Brackets are 95% intervals from deleting each autosome in turn, conditional on the estimated weights. The [methods](methods.md) cover samples, genomic definitions, sensitivity tests, uncertainty and reproduction. The [initial predictions](../inside_genes/predictions.md) preceded the first DNA comparison. I designed [this follow-up](plan.md) after seeing those results.

## The comparison

I kept the [histone analysis](../polycomb/joint_methyl.md) and its 288 assignments of adult H3K27me1 and H3K36me2 libraries. Higher or lower means above or below the panel median genotype change in a 4,001 bp window. A high response can mean less loss. Two contrasts answer different questions.

* **Discordant** compares lower H3K27me1 and higher H3K36me2 against the reverse. This is the combination with more RNA loss.
* **Concordant** compares higher changes in both marks against lower changes in both. This is the combination with less local H3K27me3 gain.

I refit the four groups after adding control total modified CG and 5hmCG at P12 and in adults. Each comparison balances every region under study. I used separate DNA pools to estimate control levels and test genotype changes, then switched their roles. The groups already balanced local H2AK119ub and H3K27ac controls and changes, baseline transcription and other properties. The gene subset has its own weights.

## Distant gene bodies

Of 760 expressed genes with one nominated site, 731 retain unambiguous gene sequence farther than 10 kb from **all** 4,752 summits. The 1,257,304 measured dyads there are distinct. I compared the same 731 genes at the center, in the 3–10 kb flanks and in these distant regions.

| Distant response | Lower me1, higher K36me2 | Reverse | Adult difference [genomic interval] | P12 difference | Adult minus P12 [genomic interval] |
|---|---:|---:|---:|---:|---:|
| Total modified CG | +0.42 | −0.06 | +0.48 [0.21, 0.75] | −0.02 | +0.50 [0.22, 0.78] |
| 5mCG | +2.89 | +1.90 | +0.99 [0.36, 1.62] | +0.02 | +0.97 [0.37, 1.56] |
| 5hmCG | −2.47 | −1.95 | −0.52 [−1.03, −0.01] | −0.04 | −0.47 [−0.96, 0.01] |
| 5hmCG as % of typed modifications | −3.09 | −2.35 | −0.74 [−1.36, −0.13] | −0.05 | −0.69 [−1.27, −0.10] |

The share uses each group's 5hmCG divided by 5mCG + 5hmCG within a pool. Averaging gene-specific shares at the 729 genes with typed modification in every region and library gives −0.69 [−1.30, −0.08]. The relative composition result supports the prediction. Absolute 5hmCG is less certain. Balancing second moments too gives −0.47 [−1.03, 0.09] for 5hmCG and +1.00 [0.31, 1.68] for 5mCG.

All four sex-by-batch contrasts agree in direction. Adult batch 1, with different animals from the H3K36 assays, gives +1.04 for 5mCG and −0.54 for 5hmCG. Batch 2, with shared animals, gives +0.94 and −0.50. Each DNA library pools three mice. The four 5mCG differences span +0.91 to +1.11. The 5mCG estimate was positive for 314/361 and 298/355 genes with nonzero weight in the respective groups. A gene can enter both across assignments. The matched weighted medians were +2.52 and +1.61. The distinction concerns the size of a common response.

**The evidence does not localize this gene association exclusively to the distant body.** On these same 731 genes, subtracting the center contrast from the distant one gives +0.40 [−0.51, 1.32] for 5mCG, −0.53 [−1.32, 0.25] for 5hmCG and −0.12 [−1.17, 0.93] for total modification. A separate comparison at 638 clean whole genes, including their centers, gives +1.04 [0.33, 1.74] for 5mCG and −0.50 [−0.91, −0.10] for 5hmCG. The whole-gene minus center intervals also span zero.

[Paired estimates](results/paired.tsv) · [Individual libraries](results/pools.tsv.gz) · [Observed distributions](results/distributions.tsv) · [All contrasts](results/effects.tsv.gz)

## How much follows transcription?

The discordant RNA difference in four reserved adult controls and four mutants across all 760 genes is −0.225 log₂ with the original weights and −0.196 [−0.283, −0.109] after balancing control DNA at the center. The corresponding total DNA response at these centers is +0.45 [−0.85, 1.76]. A larger total gain at the summit remains uncertain.

| Additional balance in the same 731 genes | Held gene RNA, log₂ | Distant 5mCG | Distant 5hmCG | Distant total |
|---|---:|---:|---:|---:|
| DNA controls in all three regions | −0.158 | +0.99 | −0.52 | +0.48 |
| Also local H3K36me3 control and change | −0.130 | +0.94 | −0.43 | +0.52 |
| Also adult gene RNA change in three other controls and mutants | −0.003 | +0.36 | −0.08 | +0.28 |

The last adjustment changes the 5mCG contrast by −0.58 [−0.76, −0.40] and 5hmCG by +0.34 [0.16, 0.52] relative to the H3K36me3-adjusted comparison. After adjustment, the residual total is +0.28 [−0.09, 0.65] and the held RNA difference is −0.003 [−0.091, 0.084]. In the reserved histone libraries, the H3K27me1 and H3K36me2 contrasts remain −0.30 and +0.19 on their respective log₂ scales. Before matching on RNA they were −0.35 and +0.21.

This supports a link with transcriptional state. Matching on the response can remove part of a shared biological effect and changes the comparison population. It cannot establish whether transcription, DNA modification or cell composition drives the association. [RNA estimates](results/rna.tsv) · [Held mark checks](results/markers.tsv) · [H3K36me3 caveat](../polycomb/specificity.md)

## The full summit panel

Over all 4,752 windows the discordant adult difference in total modification is −0.13 [−1.38, 1.11]. The concordant difference is +1.19 [0.37, 2.01], including +1.12 [0.78, 1.46] 5hmCG. The original groups differed by +4.23 points of control total and +2.88 points of control 5hmCG here. In held adult controls after matching, those differences are +0.005 and +0.105. The concordant adult response persists after matching those levels. At P12 the 5hmCG contrast is +0.05 [−0.04, 0.14], giving an age interaction of +1.07 [0.75, 1.39].

I then retained 4,738 sites with complete 3–10 kb flanks and fit both regions together. Flanks use the same 1 kb tiles as the histone study. I subtracted the center response from the flank response in each library.

| Comparison | Adult center | Adult flank | Flank minus center [genomic interval] | Adult minus P12 spatial contrast |
|---|---:|---:|---:|---:|
| Discordant 5mCG | +0.16 | +1.05 | +0.88 [0.18, 1.59] | +0.75 [0.04, 1.47] |
| Discordant 5hmCG | −0.29 | −0.30 | −0.01 [−0.37, 0.35] | −0.08 [−0.38, 0.22] |
| Concordant 5mCG | +0.04 | +0.05 | +0.02 [−0.42, 0.46] | −0.03 [−0.42, 0.36] |
| Concordant 5hmCG | +1.11 | +0.21 | −0.90 [−1.28, −0.52] | −0.87 [−1.24, −0.51] |

The discordant flank 5mCG changes are +4.62 versus +3.57. At the center, concordant 5hmCG changes are +1.09 versus −0.03. The direct difference between the two spatial contrasts (discordant minus concordant) is +0.87 [−0.17, 1.90] for 5mCG and +0.89 [0.36, 1.43] for 5hmCG. This last comparison was prompted by the spatial results and equals −2 times the marginal H3K27me1 contrast. The marginal H3K36me2 comparison gives +0.45 [0.17, 0.73] for 5mCG and −0.46 [−0.71, −0.20] for 5hmCG, with almost no net total contrast across positions (−0.01 [−0.43, 0.41]).

For the discordant 5mCG and concordant 5hmCG spatial differences respectively, matching second moments gives +0.87 and −0.84. Keeping only assignments that avoid the disputed H3K36me2 S8 sample gives +0.91 and −0.89. Replacing tile boundaries with the earlier exact 2,001–10,000 bp distances gives +0.81 and −0.91.

### Do neighboring summits account for this?

The raw panel contains 275,818 center dyad observations at 269,496 distinct positions. Before flank masking, 54,868 positions occur in a center and another landmark's flank. The chromosome deletions keep all repeated observations together.

Limiting the fitted weights to 2,734 summits with no other eligible summit within 22 kb weakened both spatial differences. The restriction also changes covariate balance, so I [refit the model separately](results/subset_effects.tsv) within these 2,734 sites and the 2,004 sites with neighbors.

| Adult flank minus center | Isolated | With neighbors | Difference, with neighbors minus isolated |
|---|---:|---:|---:|
| Discordant 5mCG | +0.47 [−0.07, 1.01] | +1.47 [0.25, 2.70] | +1.01 [−0.07, 2.08] |
| Concordant 5hmCG | −0.64 [−1.02, −0.27] | −1.14 [−1.83, −0.46] | −0.50 [−1.25, 0.25] |

The concordant 5hmCG contrast at isolated centers is +0.75 [0.55, 0.96]. Shared CpGs between landmarks cannot explain that result. The discordant spatial 5mCG contrast is less certain at isolated sites. Neither direct comparison establishes a difference by neighborhood. These subgroups were examined after seeing the attenuation.

## Confidence and limitations

* I re-read the integer counts and checked every earlier window, exact flank, whole-gene and distant estimate to within 3.1 × 10⁻¹² points. The reconstructed 4,752 and 760 landmark weights agreed with the original to within 1.1 × 10⁻¹⁶. I matched [1,620 estimates and their interval endpoints](results/prior_check.tsv) to within 5 × 10⁻⁹ points.
* All [6,912 main and sensitivity fits](results/verified.tsv) and [1,152 subsequent subset fits](results/subset_verified.tsv) passed support. In 5,355 fits the first numerical optimization stopped short of its success flag. Refining the same moment equations changed no weight by more than 3 × 10⁻⁹ and left the maximum standardized discrepancy below 3 × 10⁻¹⁵. I separately checked 1,344 pool differences from the saved weights to within 6 × 10⁻¹³ points.
* In the [held controls](results/control_check.tsv), absolute standardized differences in total and 5hmCG across the two focal contrasts and both ages were below 0.019 for the 4,738-site fit and 0.049 for the 731-gene fit. The weighted distributions can still differ, and matching means of total and 5hmCG does not match every ratio. The [minimum effective sizes](results/support.tsv) after averaging rotations were 738 and 117 per arm, respectively. Neither sites nor repeated assignments are independent animals.
* The paired spatial comparisons test where the DNA associations differ. They cannot identify a methylation enzyme, a direction of causation, or a signal within a single cell type. The 731-gene comparison tests differences **between genes**. The [earlier within-gene H3K36me2 comparison](../inside_genes/README.md) tests a different question.

[Analysis plan](plan.md) · [Methods and commands](methods.md) · [Files and checksums](results/full_inventory.tsv) · [Suggested index entries](index_updates.md)
