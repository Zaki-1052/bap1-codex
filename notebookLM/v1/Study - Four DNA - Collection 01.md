# Study - Four DNA - Overview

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


---

# Study - Four DNA - Methods

<!-- investigations/four_dna/methods.md -->
# Measurements, checks and reproduction

## Experimental units

These are **mutant minus control** estimates in Bap1 cerebellum. For each age, the DNA data contain four evoC pools of three mice per genotype. Two are male and two female. P12 uses two pool suffixes per sex in one preparation batch. The adult samples use one library per sex per genotype in each of two batches. Adult batch 2 shares the 12 listed animals used for H3K36me2 and H3K36me3. Batch 1 has different animal labels. Comparing adult batches therefore probes an important source of dependence. H3K27me1 was measured at P63 and P78 and has no matched animal tags in the rotation table. The RNA and DNA outcomes are from separate library sets. I do not assume mouse matching across them.

P12 is the experimental label. Three contributors have date differences of 11 days. Adult is not necessarily P60. Maturation, processing and pipeline versions change between the ages. A difference between age-specific genotype effects is a cross-sectional interaction. It does not establish a developmental transition in the same cells.

[Pool labels and offsets](../acquisition/results/libraries.tsv) · [Cohort review](../cohorts/README.md) · [Early assignments](../cohorts/results/P12_evoC.tsv) · [Adult assignments](../cohorts/results/adult_evoC.tsv) · [H3K36 crosswalk](../cohorts/results/k36_to_pools.tsv) · [Histone libraries](../polycomb/results/rebalance/libraries.tsv) · [RNA samples](../rna/tables/public_rnaseq_biology.tsv)

## Loci and signals

* [Main panel](../polycomb/results/methyl_keys_main.tsv) contains 4,752 autosomal adult H2AK119ub gain summits with H3K27ac and without H3K27me3 in the Epi control peak annotation. The assay's alternative 401 bp acetylation intersection includes 3,671 of them. [Previous check](../../logs/inside_four_typed.log). The 4,001 bp window spans −2,000 through +2,000 from the zero-based summit in mm10. BED intervals are half-open.
* [Gene panel](../polycomb/results/methyl_keys_genes.tsv) contains 760 expressed genes with one of these windows each. The entire interval falls inside one coding gene with concordant assignment in GENCODE vM10 and vM25. The [selection procedure](../polycomb/genes.md) chose the largest control acetylation signal per gene, then required joint RNA base mean ≥100. No gene had to be differentially expressed. The panel uses its own median splits and weights.
* [Near flanks](../polycomb/results/rebalance/flank_tiles_3_10.parquet) combine offsets −10 to −3 and +3 to +10 of the 1 kb tile containing the summit. Distances are between tile centers. The closest and farthest bases can be 2,001 and 10,999 bp from the summit. Both sides combined omit that landmark's window. I require all 16 tiles to avoid Cre, artifact and gap intervals. The previous flank used exact absolute distances 2,001–10,000 bp and supplies a sensitivity test. Neither flank has to stay within the gene. The near tiles can overlap the distant body by up to 999 bp on a side, and can intercept another landmark's center. [Raw audit](logs/inputs.log) quantifies genomic reuse over the full panel before masking. The isolation sensitivity restricts to summits more than 22 kb from every other one of the 4,752.
* [Gene and distant intervals](../inside_genes/results/four_coordinates.tsv.gz) use the entire GENCODE vM25 gene or its [unambiguous portions](../polycomb/code/coding_units.py) outside gaps, blacklists and the ±10 kb neighborhoods of **every** one of the 4,752 summits. These are gene spans, including introns. The entire gene includes the window. The distant portion has no shared CpG with any primary window. A mask touching the entire gene interval excludes it in the whole-gene analysis, but clean pieces may remain in the distant analysis. Each comparison keeps landmarks with observations in every region it compares.
* [Count calculation](inputs.py) uses the plus C of each CpG dyad observed in all 16 pools. I rechecked each autosome against [input checksums](../acquisition/results/tiles.tsv) and computed library means from integer counts. T is all modified CG including untyped calls, M is 5mCG, H is 5hmCG. Each is a percentage with denominator num_modC + num_C. I average each dyad's percentage within an interval, then weight intervals per pool. An additional untyped column is T − M − H. The H share among typed modifications uses 100 H/(M + H), first from arm means for each pool (share_group) and separately calculated within landmarks then averaged (share_region). The latter excludes a landmark from all compared regions if **any** of its 16 libraries in any compared region has no typed modification. All raw means and counts were rechecked for the window, gene, distant and previous flank. [Core measurement details](../../code/core/README.md).

## Assignments and controls

I reconstructed the [four histone assignments](../polycomb/joint_methyl.md) from [frozen signals](../polycomb/results/rebalance/README.md). Each mark splits sites above versus at or below the panel median of its mutant minus control signal. I calculate these cuts on the complete primary panels before any restriction for paired comparisons. A higher change can mean less loss. H3K27me1 uses log₂(CPM + 0.25) from MAPQ ≥30 fragment midpoints and H3K36me2 uses log₂(1 + plotting signal). These measure relative signal. All eight assignments of H3K27me1 library roles cross all 36 sex-balanced assignments of H3K36me2 roles. Selection, baseline and validation use disjoint libraries for each mark within a rotation. The S8 sensitivity confines H3K36me2 index 4 to the baseline-control role in 96 assignments, avoiding the disputed mutant sample for selection and validation.

The [maximum entropy solver](../polycomb/code/cross_design.py) separately normalizes four nonnegative columns. I use the original [main common terms](../polycomb/results/rebalance/meta.json) or the [gene terms](match.py) from [the gene analysis](../polycomb/code/methyl_disjoint.py). Both include local H2AK119ub and H3K27ac control and genotype changes, control accessibility, sequence and coverage features, control RNA, and baseline estimates for the two nominated marks. They also equalize first and second moments of each selected mark within its own high or low level across the opposite mark. I require effective size 1/Σw² ≥40 for the main panel or ≥20 for genes, largest weight ≤0.35 and maximum residual standardized difference ≤10⁻⁶ in each fit. The numerical refinement solves the same moment equations after the initial optimization. I average weights equally over supported common rotations. One site can thus contribute to several arms. A repeated rotation is never an additional animal, independent assignment or genomic observation.

The original fit is verified against each full-panel weight column. The frozen comparisons subset the original columns to eligible sites and renormalize in each arm. The new fits balance **both** P12 and adult control means of T and H separately for every included region. One fit uses the two controls of P12 suffix 1 and the two adult batch 1 controls. I evaluate it in P12 suffix 2 and adult batch 2 control and mutant samples only. I reverse these roles and average the four resulting sex-by-suffix or sex-by-batch differences. Thus no DNA control supplies both a matching variable and an outcome within the same fit. The common-site coverage criterion uses all libraries. Histone nominations can share animals with adult batch 2 even when its *DNA* did not supply matching variables.

Second moments square the control mean within each suffix or batch. The separate tri comparison adds first and second moments of H3K36me3 mean control and change over all six libraries per genotype to the first-moment DNA model. See [assay caveat](../polycomb/specificity.md). The rna comparison additionally balances the mean adult gene RNA response of indices 1, 2 and 4 per genotype. Those same three control indices already supply the RNA baseline. I score the separate adult RNA libraries 3, 5, 6 and 7 per genotype with log₂(normalized count + 0.5), average the two DNA-weight fits, then regress the library scores on genotype and age/sex/collection strata. The two P50 males per genotype share a stratum. [Prior count calculation](../inside_genes/four_regions.py) · [Salmon counts](../rna/tables/salmon_joint_unadjusted_normalized_counts.tsv). These checks condition on potential consequences of Bap1 loss and do not estimate mediation.

## Uncertainty and evidence files

Each genomic interval is the estimate ± a t multiplier with 18 degrees of freedom times the delete-one-autosome jackknife standard error. I use the same deletion and renormalize fixed weights across all sides, arms, folds and ages. This measures sensitivity to genomic sampling, conditional on the selections and weights. The intervals omit uncertainty from estimating those weights and assume exchangeable chromosomal contributions despite variable chromosome sizes. DNA pool intervals use a t reference on four genotype differences per age, with a Welch approximation for adult minus P12. They are descriptive. Folds share fitted weights, use each other's controls and may share litters. The RNA intervals use residual variation with four degrees of freedom. None combines genomic and animal uncertainty, accounts for all prior searches or supplies simultaneous coverage.

[Complete contrasts](results/effects.tsv.gz) contain each arm, discordant (lowM_highK − highM_lowK), concordant (highM_highK − lowM_lowK), K and me1 marginal high minus low changes, and their interaction. Here M in an arm name means H3K27me1 and K means H3K36me2. M in a DNA form field means 5mCG. Stage interaction means adult genotype contrast minus P12. For P12 the b1 and b2 columns refer to pool suffixes. At each age f1, f2, m1 and m2 retain the sex-specific values. The difference between any two bands in a row uses the same landmark weights. Methods with minus in the name compare weighting schemes on the same assay readouts. published_weights rows verify the earlier single-region analyses.

[Pool measurements](results/pools.tsv.gz) · [Original estimates and interval verification](results/prior_check.tsv) · [Control balance by fold](results/control_check.tsv) · [Per-arm support](results/support.tsv) · [Genome-wide count checks](results/raw_check.tsv) · [Optimization and numerical verification](results/verified.tsv) · [Held histone and RNA checks](results/markers.tsv) · [Held gene RNA](results/rna.tsv) · [Distributions](results/distributions.tsv) · [Result inventory](results/inventory.tsv)

In the distributions table, counts refer to positive-weight sites per arm, classified by the sign of their difference across all four adult pools per genotype. The weighted quantiles and pooled positive fractions use the mean of the two fold-specific weights. The held-batch positive fraction instead tests each adult batch with weights learned on the other. These directions describe noisy estimates. There is no threshold for differential methylation.

## Reproduction

The [frozen sources](results/sources.tsv) are under research. Checksums refer to those exact files, including the [previous DNA matrix](../inside_genes/results/four_dna.parquet) and [rotation inputs](../polycomb/results/rebalance/README.md). The independent integer-count audit additionally needs the autosomal files in work/retained/cg and work/retained/quant/{P12,adult}. [File inventory and regeneration](../../manifests/retained_files.tsv) · [Adult export details](../counts/methods.md) · [Prior DNA extraction](../inside_genes/four_regions.py) · [Prior reduction](../inside_genes/four_effects.py) · [Polycomb rebuild](../polycomb/reproduction.md).

Run in a fresh working copy with the configured [environment](../../code/activate.sh). Each step sources it. [run.sh](run.sh) reserves a named log and refuses to overwrite an existing one. The second argument supplies a fresh log suffix. Re-executing analysis steps replaces derived tables. With the existing [flank table](results/tile.parquet) and sources, matching and downstream calculations can run without the retained raw counts. The individual model list in PARTS selects which fits to rebuild.

```bash
cd /data2/codex/research/investigations/four_dna
bash run.sh inputs repeat
PARTS="main/original main/dna main/squares" bash run.sh match main_repeat
PARTS="genes/original genes/dna remote/dna body/dna genes/squares" bash run.sh match genes_repeat
PARTS="remote/squares" bash run.sh match squares_repeat
PARTS="remote/tri remote/rna" bash run.sh match extra_repeat
PARTS="sides/dna sides/squares" bash run.sh match sides_repeat
bash run.sh effects repeat
bash run.sh verify repeat
bash run.sh brief repeat
SUBSET=solo bash run.sh subset_fit solo_repeat
SUBSET=nearby bash run.sh subset_fit nearby_repeat
bash run.sh subset_effects repeat
```

[inputs.py](inputs.py) reconstructs the near flank and verifies the earlier matrix. [match.py](match.py) creates one table per fit family each for solver status, arm diagnostics and averaged landmark weights. The original fit uses the same [solver](../polycomb/code/cross_design.py) as the histone analysis. [effects.py](effects.py) reads the averaged weights. [verify.py](verify.py) checks the held estimates by calculating genotype changes within landmarks first, matching DNA by sample metadata. The matching and estimation are deterministic. Numerical equality refers to calculated values. Compressed files can differ in metadata.

[Original DNA execution](../../logs/inside_four_extract.log) · [Earlier undefined share](../../logs/inside_four_est.log) · [Earlier correction](../../logs/inside_four_typed.log) · [Audit](logs/inputs.log) · [Main fit](logs/match_main.log) · [Gene fits](logs/match_genes.log) · [Flank fits](logs/match_sides.log) · [Estimation](logs/effects_complete.log) · [Verification](logs/verify.log)

The [first gene command](logs/match_genes.log) originally included remote/squares, remote/tri and remote/rna in the same PARTS list. It returned exit 143 during remote/squares. There was no Python traceback or reported cause. The [recovery note](logs/recovery.txt), [squares rerun](logs/match_squares.log) and [other gene fits](logs/match_extra.log) preserve this history. [Interim check](interim.py) and [output](logs/interim.log) use only completed primary fits. [Compact extraction](brief.py) and [inspection log](logs/brief.log) select rows from the complete data. The inventory is made before that optional extraction.

The [first full estimation](logs/effects.log) exited 1 during the centered flank sensitivity because effects.py lacked the import for COLS, the list of DNA library fields. I added it from inputs.py and reran the entire reduction. This did not change the fits.

The subsequent isolation test used [subset_fit.py](subset_fit.py) for [isolated](logs/subset_fit_solo.log) and [nearby](logs/subset_fit_nearby.log) summits. Both sets keep the full 4,752-site median cuts, then restrict the 4,738 complete sites and refit. [subset_effects.py](subset_effects.py) computes the contrast between sets within each pool and chromosome deletion. [Control differences](results/subset_control.tsv) · [Weight summary](results/subset_support.tsv) · [Run log](logs/subset_effects.log) · [Independent check](results/subset_verified.tsv) · [Full output inventory](results/full_inventory.tsv). The only change to match.py after the main runs adds an optional filter. [Reverse diff](logs/before_subsets.patch) recovers that exact earlier version. The prior effects.py differs only by the missing COLS import.

Each prefix in [the fit summary](results/verified.tsv) corresponds to analysis_method filenames. The original weight verification uses original in place of frozen. Files with the checks suffix contain each held marker mean by assignment. In [the marker contrasts](results/markers.tsv), checked_m and checked_k use only verification libraries in each rotation. The held_rna column uses gene log₂ normalized counts for the expressed-gene panels and 25 kb nuclear logCPM for the main and sides panels. These are not equivalent expression units. training_rna is the adult response in the three pairs available for adjustment. The fits suffix contains solver diagnostics and the weights suffix the exact averaged weights. For original fits, train 1 is a placeholder since DNA never entered that design.
