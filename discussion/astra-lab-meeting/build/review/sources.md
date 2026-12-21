# BAP1 chromatin analysis with Astra 6.3

Zara Alibhai · Ferguson Lab · UC San Diego

[Editable PowerPoint](BAP1.pptx) · [PDF preview](BAP1.pdf)

Slides 1–26 form the talk. Slides 27–30 cover chemistry, accessibility, pair detection and RNA thresholds. The manuscript language and experimental priorities are proposals for the lab.

The plots are high-resolution crops of the linked original PDFs. Open the first PDF under a figure to see its full caption and neighboring panels. Tables and annotations are editable in PowerPoint. All paths below are relative to this index. Speaker notes give vault-root paths.

Mutant minus control is the default direction. Points mean percentage points. Adult deep EM-seq and evoC reuse the same 24 mice in four pools per genotype. Chromosome intervals describe genomic sensitivity with samples fixed. Pool and library intervals address sample variation. None accounts for every exploratory choice.

## 01 · Bap1 loss narrows the 5hmCG gap between genes but widens it within the top 584

scale_contrast A

Rank 2,922 genes by mean H3K27ac in an external normal P20 granule reference. Navy compares the top and bottom 584 genes. Green compares the highest and lowest fifths of 5 kb intervals inside each top gene. Give each gene one vote. Between genes the adult gap falls from 17.15 to 14.47. Within the top 584 it grows from 6.25 to 8.04. Both lines come from the same mutant and control preparations.

Each open point represents one of four pools per genotype, three mice per pool. These are granule-enriched bulk preparations. The top fifth was explored after seeing the broader pattern.

- [research/synthesis/figures/scale_contrast.pdf](../../research/synthesis/figures/scale_contrast.pdf)
- [research/synthesis/data/contrast_levels.tsv](../../research/synthesis/data/contrast_levels.tsv)
- [research/synthesis/code/contrast_figure.py](../../research/synthesis/code/contrast_figure.py)
- [research/investigations/gene_contacts/scale.md](../../research/investigations/gene_contacts/scale.md)
- [research/reviews/synthesis_scale_check/top_summary.tsv](../../research/reviews/synthesis_scale_check/top_summary.tsv)
- [research/investigations/cohorts/README.md](../../research/investigations/cohorts/README.md)

## 02 · How the investigation unfolded

Investigation record  /  PROCESS · STATUS · FABLE_FINAL

On December 18 Pacific time I launched the first investigation. I supplied additional measurements and directed the closing audit. The first report and separate Hi-C check preceded the handoff to Opus. Opus 5.5 took over December 19 at 09:54 UTC. Fable advised that work and wrote a separate review before the second Astra investigation.

These reviews reuse the same observations. Agreement checks reasoning and arithmetic. It adds no animals.

- [astra-bap1/GOAL.md](../../astra-bap1/GOAL.md)
- [astra-bap1/PROCESS.md](../../astra-bap1/PROCESS.md)
- [astra-bap1/CONTEXT.md](../../astra-bap1/CONTEXT.md)
- [astra-bap1/PHASE_2.md](../../astra-bap1/PHASE_2.md)
- [research/FINDINGS.md](../../research/FINDINGS.md)
- [research/OPUS_REPORT.md](../../research/OPUS_REPORT.md)
- [research/reviews/FABLE_REVIEW.md](../../research/reviews/FABLE_REVIEW.md)
- [research/STATUS.md](../../research/STATUS.md)
- [research/FABLE_FINAL.md](../../research/FABLE_FINAL.md)

## 03 · Matching weakened the case for PRC2 recruitment

Opus audit  /  me3_matching · summary

Compare the adult change in H3K27me3 library share in active bins inside ubiquitin gain peaks versus outside tested peaks. Four mutant–control comparisons span three dates. The raw changes were +1.135 versus +0.477 log₂. Read the up-vs-none rows. Coarsened matching on chromatin features including starting signal, acetylation loss and width leaves 80% of gain territory.

The populations differ after matching. Neither a mark nor this adjustment measures recruitment. This revision addressed interpretation, not a counting error.

- [research/OPUS_REPORT.md](../../research/OPUS_REPORT.md)
- [research/reviews/opus_audit/SUMMARY.md](../../research/reviews/opus_audit/SUMMARY.md)
- [research/reviews/opus_audit/me3_matching/README.md](../../research/reviews/opus_audit/me3_matching/README.md)
- [research/reviews/opus_audit/me3_matching/results/summary.tsv](../../research/reviews/opus_audit/me3_matching/results/summary.tsv)
- [research/reviews/opus_audit/me3_matching/code/analysis.py](../../research/reviews/opus_audit/me3_matching/code/analysis.py)

## 04 · Most of the widening comes from the top fifth

scale_contrast B

There are 62,567 intervals in 2,922 genes with at least six sampled 5 kb bins each. The top group contributes 2,441 intervals per tail. Longer genes are favored. Each dot is a mutant–control contrast matched by sex and batch. The top estimate is +1.79 points with a 95% pool interval of +1.55 to +2.03. The rest average −0.007.

The interval covers four observed pool contrasts. It does not account for choosing this fifth after inspecting the results.

- [research/synthesis/figures/scale_contrast.pdf](../../research/synthesis/figures/scale_contrast.pdf)
- [research/synthesis/data/contrast_fifths.tsv](../../research/synthesis/data/contrast_fifths.tsv)
- [research/synthesis/data/contrast_high.tsv](../../research/synthesis/data/contrast_high.tsv)
- [research/synthesis/code/contrast_figure.py](../../research/synthesis/code/contrast_figure.py)
- [research/investigations/gene_contacts/scale_methods.md](../../research/investigations/gene_contacts/scale_methods.md)
- [research/investigations/gene_contacts/results/scale_change.tsv](../../research/investigations/gene_contacts/results/scale_change.tsv)
- [research/reviews/synthesis_scale_check/top_summary.tsv](../../research/reviews/synthesis_scale_check/top_summary.tsv)

## 05 · A smaller 5hmCG loss can hide a larger fall in share

scale_contrast C  /  contrast_high · contrast_terms

For the same observations, the 5hmCG fraction equals the classified modified fraction times its hydroxymethylated share. Reported total also includes unresolved modified calls. Use only 5mCG plus 5hmCG for the identity. The share falls 4.47 points at high positions versus 3.01 at low positions. Total rises 4.55 points at high positions while it falls 0.59 at low positions.

More methylated substrate can lower the share. Neither a smaller all-CG loss nor a falling share establishes protection or an oxidation rate.

- [research/synthesis/data/contrast_high.tsv](../../research/synthesis/data/contrast_high.tsv)
- [research/synthesis/data/contrast_terms.tsv](../../research/synthesis/data/contrast_terms.tsv)
- [research/synthesis/code/contrast_figure.py](../../research/synthesis/code/contrast_figure.py)
- [research/investigations/gene_contacts/scale_methods.md](../../research/investigations/gene_contacts/scale_methods.md)
- [research/FABLE_FINAL.md](../../research/FABLE_FINAL.md)

## 06 · Does the top fifth form a distinct class?

gene_contacts  /  scale_overlap · ac20, remaining, width 0.1

Fable pointed out that total and share change gradually across fifths. Their product can appear to jump. Require shared high AND low local H3K27ac levels in joint 0.1 log₂ strata. Restriction alone changes +1.80 to +0.19. Reweighting those same 134 and 219 genes yields −0.06, with a 95% pool interval of −0.56 to +0.45.

We cannot extend the matched result to genes without matches. A second P21 ranking reproduces the direction with a much weaker local contrast.

- [research/FABLE_FINAL.md](../../research/FABLE_FINAL.md)
- [research/investigations/gene_contacts/scale.md](../../research/investigations/gene_contacts/scale.md)
- [research/investigations/gene_contacts/results/scale_overlap.tsv](../../research/investigations/gene_contacts/results/scale_overlap.tsv)
- [research/investigations/gene_contacts/results/scale_fifths.tsv](../../research/investigations/gene_contacts/results/scale_fifths.tsv)
- [research/investigations/gene_contacts/code/scale_support.py](../../research/investigations/gene_contacts/code/scale_support.py)

## 07 · 5hmCG can even rise inside ubiquitin gain peaks

gene_chemistry A

Compare mutant minus control at both ages. The difference between the two regions grows by 1.713 points [1.482, 1.944] across pools, driven mainly by the rest of the gene. In the 2,237 genes with measurable share, the share drops 2.39 points inside and 1.89 outside. Only inside does the amount term outweigh it.

Control total starts near 37% versus 82%. Restricting both sides to accessible sites nearly removes the contrast in 645 genes. See backup 28.

- [research/synthesis/figures/gene_chemistry.pdf](../../research/synthesis/figures/gene_chemistry.pdf)
- [research/synthesis/code/figures.py](../../research/synthesis/code/figures.py)
- [research/synthesis/data/gene_age.tsv](../../research/synthesis/data/gene_age.tsv)
- [research/synthesis/data/gene_components.tsv](../../research/synthesis/data/gene_components.tsv)
- [research/investigations/discordance/chemistry.md](../../research/investigations/discordance/chemistry.md)
- [research/reviews/synthesis_gene_check/results/development.tsv](../../research/reviews/synthesis_gene_check/results/development.tsv)
- [research/reviews/synthesis_gene_check/results/geography.tsv](../../research/reviews/synthesis_gene_check/results/geography.tsv)

## 08 · CAC and compartment shifts track different DNA changes

synthesis_region_check  /  profiles

Rank the same bins by protected CAC in four male EM-seq pilot mice on the left and by P13 PC1 change on the right. Higher PC1 means a shift toward A. Predictors come from animals outside the female pools. Read the diagonal. Pearson r is .392 for CAC with total and .439 for PC1 with share. The other correlations are .037 and .009. The bottom left bends down at the extreme.

A single perturbation with effects that vary by context still fits. PC1 is a regional correlate. It does not show that a compartment change drove oxidation.

- [research/reviews/synthesis_region_check/results/profiles.pdf](../../research/reviews/synthesis_region_check/results/profiles.pdf)
- [research/reviews/synthesis_region_check/results/response_rank.tsv](../../research/reviews/synthesis_region_check/results/response_rank.tsv)
- [research/reviews/synthesis_region_check/results/figure.tsv](../../research/reviews/synthesis_region_check/results/figure.tsv)
- [research/reviews/synthesis_region_check/code/plot.py](../../research/reviews/synthesis_region_check/code/plot.py)
- [research/reviews/synthesis_region_check/methods.md](../../research/reviews/synthesis_region_check/methods.md)
- [research/reviews/synthesis_region_check/README.md](../../research/reviews/synthesis_region_check/README.md)
- [research/investigations/cohorts/README.md](../../research/investigations/cohorts/README.md)

## 09 · The change in 5hmCG share follows the gene

contact_choice A  /  repeat_grid

Use P13 control Hi-C to rank partners. Compare adult genotype effects between DNA batches, swapping focal and partner batches. Weight each focal gene equally. Look left of the dashed line. Among 75,556 comparisons in 1,938 genes favoring the other gene, the magenta share advantage stays positive. The plotted values are differences of rank correlations.

Gene identity tracks expression and cell class. Holding both identities and distance fixed gives inconclusive evidence about changes of contact preference. No transmission mechanism follows.

- [research/synthesis/figures/contact_choice.pdf](../../research/synthesis/figures/contact_choice.pdf)
- [research/synthesis/code/figures.py](../../research/synthesis/code/figures.py)
- [research/synthesis/data/contact_ranges.tsv](../../research/synthesis/data/contact_ranges.tsv)
- [research/investigations/gene_contacts/results/repeat_grid.tsv](../../research/investigations/gene_contacts/results/repeat_grid.tsv)
- [research/investigations/gene_contacts/results/mutant_response.tsv](../../research/investigations/gene_contacts/results/mutant_response.tsv)
- [research/investigations/gene_contacts/README.md](../../research/investigations/gene_contacts/README.md)
- [research/reviews/synthesis_partner_check/results/exact.tsv](../../research/reviews/synthesis_partner_check/results/exact.tsv)

## 10 · H2AK119ub shifts toward active sites by P12

synthesis_activity  /  curves B

Compare the top-to-bottom decile ratio in mutants versus controls, using H2AK119ub 1–3 kb from each site. Subtract the mean across deciles for display. Follow the right-hand rise at each age. P12 has four libraries per genotype for each mark. Adult has six for ubiquitin and five for acetylation.

Dashed splits reuse libraries. Ages span different preparations. A positive relative contrast tells us neither the absolute amount per nucleus nor which molecular change came first.

- [research/reviews/synthesis_activity/figures/curves.pdf](../../research/reviews/synthesis_activity/figures/curves.pdf)
- [research/reviews/synthesis_activity/README.md](../../research/reviews/synthesis_activity/README.md)
- [research/reviews/synthesis_activity/code/figures.py](../../research/reviews/synthesis_activity/code/figures.py)
- [research/reviews/synthesis_activity/results/rank_contrasts.tsv](../../research/reviews/synthesis_activity/results/rank_contrasts.tsv)
- [research/reviews/synthesis_activity/results/figure_deciles.tsv](../../research/reviews/synthesis_activity/results/figure_deciles.tsv)
- [research/OPUS_REPORT.md](../../research/OPUS_REPORT.md)

## 11 · Strong Polycomb sites lose distant contact preference

synthesis_contacts  /  preference A

Compare observed contacts with an expectation preserving endpoint totals within range and distance or partner chromosome. Each point is one library. Read the bottom two rows on the log axis. At ≥3 Mb the ratio falls from 5.23 to 4.15 at P13 and 2.40 to 1.83 in adults. Trans values fall from 4.35 to 3.36 and 2.57 to 1.92.

All three mutants are below all three controls at each distant range. With three per genotype the minimum exact two-sided allocation probability is .10. Absolute Polycomb loss remains unmeasured.

- [research/reviews/synthesis_contacts/figures/preference.pdf](../../research/reviews/synthesis_contacts/figures/preference.pdf)
- [research/reviews/synthesis_contacts/code/figure.py](../../research/reviews/synthesis_contacts/code/figure.py)
- [research/reviews/synthesis_contacts/results/preference.tsv](../../research/reviews/synthesis_contacts/results/preference.tsv)
- [research/reviews/synthesis_contacts/results/loop_membership.tsv](../../research/reviews/synthesis_contacts/results/loop_membership.tsv)
- [research/reviews/synthesis_contacts/README.md](../../research/reviews/synthesis_contacts/README.md)
- [research/reviews/synthesis_contacts/design.md](../../research/reviews/synthesis_contacts/design.md)

## 12 · Similar ubiquitin gains accompany opposite DNA changes

position A  /  matched 500 bp centers

Require a normal increase of at least 20 points in separate controls. Match control DNA at both ages and measured ubiquitin gain. Across assignments 761 H3K4me3/RING1B-gain and 2,733 acetylation-loss windows qualify. Compare the 500 bp centers and then the outer bands. The purple deficit reverses to +1.24 outside. Green stays positive at +2.88. Dots are four pool contrasts and bars are chromosome intervals.

Mutant chromatin defines the groups. Matching measured ubiquitin does not equalize true occupancy. These are selected exceptions, and extra adjustment can shift both groups below control.

- [research/synthesis/figures/position.pdf](../../research/synthesis/figures/position.pdf)
- [research/synthesis/code/figures.py](../../research/synthesis/code/figures.py)
- [research/synthesis/data/position.tsv](../../research/synthesis/data/position.tsv)
- [research/investigations/discordance/cores.md](../../research/investigations/discordance/cores.md)
- [research/investigations/discordance/context.md](../../research/investigations/discordance/context.md)
- [research/investigations/masking/ubiquitin.md](../../research/investigations/masking/ubiquitin.md)
- [research/FINDINGS.md](../../research/FINDINGS.md)

## 13 · Acetylation loss marks the larger central DNA gain

position B  /  discordance

Select one change of at least 0.5 log₂ with the other under 0.15 in absolute value. Compare each with peaks where both changes are small. Separate histone collection dates support selection and checking. At centers the extra change is +3.45 points for acetylation loss versus −0.33 for ubiquitin gain. At 1–2 kb the estimates are +2.62 and +1.17. Bars omit chromosomes. Dots compare pools.

Selecting on whole peaks misses local activity changes. Accounting for flanking activity shrinks the ubiquitin contrast. These data cannot separate direct recognition from activity-dependent deposition.

- [research/synthesis/figures/position.pdf](../../research/synthesis/figures/position.pdf)
- [research/synthesis/code/figures.py](../../research/synthesis/code/figures.py)
- [research/synthesis/data/position.tsv](../../research/synthesis/data/position.tsv)
- [research/investigations/discordance/README.md](../../research/investigations/discordance/README.md)
- [research/investigations/discordance/precision.md](../../research/investigations/discordance/precision.md)
- [research/reviews/FABLE_REVIEW.md](../../research/reviews/FABLE_REVIEW.md)
- [research/FABLE_FINAL.md](../../research/FABLE_FINAL.md)

## 14 · A younger mixture misses the split at the centers

synthesis_maturation  /  normal_gap A

Subtract the H3K4me3/RING1B-gain group from the acetylation-loss group. Five displayed external rows summarize seven profiles in three studies. The lab alone supplies mutants. The two symbols separate in adult mutants. The raw gap is 15.54 points. For a stricter test, also subtract the outer gap and then compare genotypes.

The intervals resample chromosomes. Unmeasured states, regional mixtures, different recombination and age-specific batches remain possible. This rejects a particular mixture prediction.

- [research/reviews/synthesis_maturation/figures/normal_gap.pdf](../../research/reviews/synthesis_maturation/figures/normal_gap.pdf)
- [research/reviews/synthesis_maturation/README.md](../../research/reviews/synthesis_maturation/README.md)
- [research/reviews/synthesis_maturation/code/figure.py](../../research/reviews/synthesis_maturation/code/figure.py)
- [research/reviews/synthesis_maturation/results/figure_values.tsv](../../research/reviews/synthesis_maturation/results/figure_values.tsv)
- [research/reviews/synthesis_maturation/results/extended_changes.tsv](../../research/reviews/synthesis_maturation/results/extended_changes.tsv)
- [research/reviews/synthesis_maturation/results/extended_bounds.tsv](../../research/reviews/synthesis_maturation/results/extended_bounds.tsv)
- [research/reviews/synthesis_maturation/code/recount.py](../../research/reviews/synthesis_maturation/code/recount.py)
- [research/reviews/synthesis_maturation/methods.md](../../research/reviews/synthesis_maturation/methods.md)

## 15 · Long genes differ in RNA despite similar ubiquitin changes

long_genes  /  lab100_contrasts · external

Take exclusive RNA-loss lists among expressed genes ≥100 kb. Balance 14 reference features without using the mutant response. The external rows have effective sizes 47.7 and 26.1. Subtract Etv1-list mutant–control effects from Brd4-list effects. Read across the first three rows, then compare the opposing changes in CG with their classified sum.

The external experiments measured different RNA compartments. The result links transcriptional vulnerability to DNA composition. It cannot establish Brd4 dependence in these mice or equivalent ubiquitin gains.

- [research/investigations/long_genes/README.md](../../research/investigations/long_genes/README.md)
- [research/investigations/long_genes/results/lab100_contrasts.tsv.gz](../../research/investigations/long_genes/results/lab100_contrasts.tsv.gz)
- [research/investigations/long_genes/results/lab100_assays.tsv](../../research/investigations/long_genes/results/lab100_assays.tsv)
- [research/investigations/long_genes/results/lab100_balance.tsv.gz](../../research/investigations/long_genes/results/lab100_balance.tsv.gz)
- [research/investigations/long_genes/reproduce.md](../../research/investigations/long_genes/reproduce.md)

## 16 · Three histone changes mark a subset with frequent RNA loss

polycomb  /  three_marks A

For each gene use one active intragenic ubiquitin gain. RNA calls use adult nuclear RNA at FDR below .05. Bars reflect chromosome variation. The raw rates are 80% versus 30%. After weighting on baseline RNA, accessibility, histone signals, location and sequence the risk ratio falls from 2.67 to 1.50 [1.20, 1.84].

The subgroup is exploratory. H3K36me3 specificity is uncertain. Both H3K36 assays share the 12 adult evoC batch 2 mice. The changes cannot establish histone conversion or causality.

- [research/investigations/polycomb/figures/three_marks.pdf](../../research/investigations/polycomb/figures/three_marks.pdf)
- [research/investigations/polycomb/residue.md](../../research/investigations/polycomb/residue.md)
- [research/investigations/polycomb/code/plot_residue.py](../../research/investigations/polycomb/code/plot_residue.py)
- [research/investigations/polycomb/results/residue_plot_combinations.tsv](../../research/investigations/polycomb/results/residue_plot_combinations.tsv)
- [research/investigations/polycomb/results/residue_genes_initial_events.tsv](../../research/investigations/polycomb/results/residue_genes_initial_events.tsv)
- [research/investigations/polycomb/specificity.md](../../research/investigations/polycomb/specificity.md)
- [research/investigations/cohorts/README.md](../../research/investigations/cohorts/README.md)

## 17 · MeCP2-GST gains track higher CAC modification

noncg  /  readout A

Use the same covered CACs outside Cre regions and group-average EM-seq. Group GST windows by DiffBind FDR .05 without selecting DNA significance. At zero, almost all of the green gain distribution lies to the right and most of the red loss distribution to the left. These are direction counts. Even 623 of 634 gain windows lacking a reference CpG show higher CAC.

This is a recombinant probe. Nearby DNA, cleavage and accessibility remain plausible contributors. The counts establish neither direct CAC recognition nor endogenous occupancy.

- [research/investigations/noncg/figures/readout.pdf](../../research/investigations/noncg/figures/readout.pdf)
- [research/investigations/noncg/README.md](../../research/investigations/noncg/README.md)
- [research/investigations/noncg/code/figures.py](../../research/investigations/noncg/code/figures.py)
- [research/investigations/noncg/results/combined_prevalence.tsv](../../research/investigations/noncg/results/combined_prevalence.tsv)
- [research/investigations/noncg/results/GST401_sensitivity.tsv](../../research/investigations/noncg/results/GST401_sensitivity.tsv)
- [research/investigations/noncg/METHODS.md](../../research/investigations/noncg/METHODS.md)

## 18 · The fivefold GST enrichment used the wrong denominator

Methylation §74  /  final · gst · eligibility_joint · gst_confirmed

Section 11 first restricted the GST export to significant 5mCG genes. Section 74 expanded the comparison population, treating missing assignments as non-gains. The sign and FDR could come from different peaks. Use 16,886 unique jointly measured symbols and a single nearest-to-TSS peak for direction and FDR. Retain the legacy DNA model for this diagnostic. The odds ratio falls to 1.79.

The first two intervals assume independent rows. The last omits chromosomes. Changing the denominator corrects an error. Choosing nearest versus local changes the estimand.

- [research/reviews/final/gst.md](../../research/reviews/final/gst.md)
- [research/reviews/audit_methylation/results/coordinated_GST_enrichment_revisions.tsv](../../research/reviews/audit_methylation/results/coordinated_GST_enrichment_revisions.tsv)
- [research/reviews/final/eligibility_joint.tsv](../../research/reviews/final/eligibility_joint.tsv)
- [research/reviews/final/coordinates/gst_confirmed.tsv](../../research/reviews/final/coordinates/gst_confirmed.tsv)
- [research/reviews/final/legacy_gene_eligibility.py](../../research/reviews/final/legacy_gene_eligibility.py)
- [research/reviews/final/gst_local_check.R](../../research/reviews/final/gst_local_check.R)

## 19 · Adult RNA provides no evidence of coordinated Tet loss

Methylation result 6  /  rna · workbook_candidates · salmon_adult_adjusted_genes

Read mutant versus control within adults. A base mean pooled across genotypes or a comparison between ages cannot estimate this contrast. The record does not establish which calculation produced the wording. All three workbook log₂ fold changes are positive and none passes BH q < .05. Requantifying the same 14 libraries with Salmon and adjusting for matched age, sex and date strata yields the right-hand estimates.

The intervals allow modest shifts. Bulk nuclear RNA cannot resolve state-specific effects, protein localization, cofactor supply or enzyme rates.

- [astra-bap1/astra-sources/research/Methylation-Paper.md](../../astra-bap1/astra-sources/research/Methylation-Paper.md)
- [research/investigations/rna/REPORT.md](../../research/investigations/rna/REPORT.md)
- [research/investigations/rna/tables/workbook_candidates.tsv](../../research/investigations/rna/tables/workbook_candidates.tsv)
- [research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv](../../research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv)
- [research/investigations/rna/analyze_salmon.R](../../research/investigations/rna/analyze_salmon.R)
- [research/synthesis/papers.md](../../research/synthesis/papers.md)

## 20 · The apparent H2AK119ub loss depends on scaling

ub_composition_main A  /  chromhmm · state_genotype_scale

Orange equalizes the 99th percentile of nonzero 50 bp bins. Many mutant gains occupy that tail, pushing the rest of each track down. Blue divides by readable autosomal signal. Dots show four dates. Hold state 3 segments fixed for −0.222 versus +0.021. Only one of four dates is negative by depth. The ±5 kb windows instead give −0.22 versus +0.03. State 12 segments retain a gain.

The figure-wide offset and the pooled state estimates use different aggregation. Neither normalization calibrates copies per nucleus. Verify panel provenance against the final artwork.

- [research/investigations/ub_composition/figures/ub_composition_main.pdf](../../research/investigations/ub_composition/figures/ub_composition_main.pdf)
- [research/investigations/ub_composition/code/figure_main.py](../../research/investigations/ub_composition/code/figure_main.py)
- [research/investigations/ub_composition/results/lab_scale_effects.tsv](../../research/investigations/ub_composition/results/lab_scale_effects.tsv)
- [research/investigations/ub_composition/README.md](../../research/investigations/ub_composition/README.md)
- [research/reviews/opus_audit/chromhmm/README.md](../../research/reviews/opus_audit/chromhmm/README.md)
- [research/reviews/opus_audit/chromhmm/results/state_genotype_scale.tsv](../../research/reviews/opus_audit/chromhmm/results/state_genotype_scale.tsv)
- [research/reviews/opus_audit/chromhmm/code/state_genotype_scale.py](../../research/reviews/opus_audit/chromhmm/code/state_genotype_scale.py)

## 21 · One Hi-C enrichment call depends on peak width

Hi-C 2E  /  synthesis · hic · replay rows 29 and 35

The export uses annotation coordinates. Of 40,852 tested adult ubiquitin rows, 40,850 are 401 bp. The full median is 2,337 bp. Reapply the whole-interval mask, so denominators change. Numerators count peaks overlapping stronger anchors. The replay uses a million label shuffles per cell and adjusts six tests per mark. Both chromosome intervals include zero.

The December 20 check at 05:04 UTC covers named exports. We do not know which version went into the artwork or whether later edits supersede it.

- [research/reviews/synthesis_contacts/versions.md](../../research/reviews/synthesis_contacts/versions.md)
- [research/reviews/synthesis_contacts/checks/lab_widths.tsv](../../research/reviews/synthesis_contacts/checks/lab_widths.tsv)
- [research/synthesis/hic/README.md](../../research/synthesis/hic/README.md)
- [research/synthesis/hic/replay.tsv](../../research/synthesis/hic/replay.tsv)
- [research/synthesis/hic/compare.tsv](../../research/synthesis/hic/compare.tsv)
- [research/synthesis/code/refresh.py](../../research/synthesis/code/refresh.py)
- [research/synthesis/code/label_replay.R](../../research/synthesis/code/label_replay.R)
- [research/synthesis/data/paper_last_check.tsv](../../research/synthesis/data/paper_last_check.tsv)

## 22 · Opus dropped half the fragments in 32 libraries

Opus audit  /  fix_rerun · fragments_validation · heldout_summary_compare

Read 1 with positive template length retained 49.73–50.22% of proper pairs in 32 P12 histone and adult RING1B libraries. The count row shows one library. The other rows summarize group effects. The audit restored both orientations, checked counts, then repeated the site comparison. Adult-selected groups vary from 3,052 to 4,751 elements across splits. The held-out adult ubiquitin reference was unaffected.

The age cohorts differ. This ratio does not estimate the fraction of development completed, and this small effect on a group mean cannot validate every individual site.

- [research/reviews/opus_audit/SUMMARY.md](../../research/reviews/opus_audit/SUMMARY.md)
- [research/reviews/opus_audit/fix_rerun/README.md](../../research/reviews/opus_audit/fix_rerun/README.md)
- [research/reviews/opus_audit/fix_rerun/results/fragments_validation.tsv](../../research/reviews/opus_audit/fix_rerun/results/fragments_validation.tsv)
- [research/reviews/opus_audit/fix_rerun/results/heldout_summary_compare.tsv](../../research/reviews/opus_audit/fix_rerun/results/heldout_summary_compare.tsv)
- [research/reviews/opus_audit/fix_rerun/results/code_changes.patch](../../research/reviews/opus_audit/fix_rerun/results/code_changes.patch)
- [research/investigations/temporal_order/results/heldout_summary.tsv](../../research/investigations/temporal_order/results/heldout_summary.tsv)

## 23 · A working model for the Bap1 phenotype

Proposed interpretation  /  SYNTHESIS · FABLE_FINAL

One hypothesis is that altered regulatory occupancy changes access to DNA, while altered transcription changes the balance of modified forms along genes. Direct recognition of H2AK119ub by DNMT3A1 could contribute to local gains. A changing substrate pool, altered oxidation or retention could each move the share.

The data do not identify reaction rates or a chain from contacts to RNA to DNA. Changes within cells and changes in the sampled cell populations can coexist.

- [research/SYNTHESIS.md](../../research/SYNTHESIS.md)
- [research/FABLE_FINAL.md](../../research/FABLE_FINAL.md)
- [research/investigations/discordance/regional.md](../../research/investigations/discordance/regional.md)
- [research/investigations/gene_contacts/activity.md](../../research/investigations/gene_contacts/activity.md)
- [research/investigations/kinetics/README.md](../../research/investigations/kinetics/README.md)
- [research/reviews/synthesis_mechanism/README.md](../../research/reviews/synthesis_mechanism/README.md)

## 24 · What the three papers could say now

Manuscript review  /  synthesis · papers

For methylation, describe the recombinant probe and the eligible gene population. Report amounts, shares and age-specific denominators. Avoid inferring TET activity from an endpoint. For histones, explain how tracks were scaled. Relative movement toward active elements survives. A limiting PRC1 pool or direct recruitment requires additional evidence.

Each claim applies to the versions supplied in this vault. The current submitted panels were not established by the audit.

- [research/synthesis/papers.md](../../research/synthesis/papers.md)
- [research/reviews/final/README.md](../../research/reviews/final/README.md)
- [research/reviews/opus_audit/SUMMARY.md](../../research/reviews/opus_audit/SUMMARY.md)
- [research/reviews/synthesis_contacts/versions.md](../../research/reviews/synthesis_contacts/versions.md)
- [research/synthesis/hic/README.md](../../research/synthesis/hic/README.md)

## 25 · Would the DNA differences persist within a cell state?

Proposed experiment  /  SYNTHESIS · What I would measure next

Use independent mice as replicates. Confirm recombination and match states on a predefined normal reference. Resolve DNA forms in matched preparations rather than assuming multi-assay measurements come from the same nucleus. Freeze the high and low intervals and the two center groups in advance. Estimate center minus outer contrasts and gene-level share within states. Predict bulk outcomes by changing only the state weights.

P21 cannot establish onset before P12. Even persistent differences would leave direct DNMT3A1 recognition versus activity-mediated deposition unresolved.

- [research/SYNTHESIS.md](../../research/SYNTHESIS.md)
- [research/reviews/synthesis_maturation/README.md](../../research/reviews/synthesis_maturation/README.md)
- [research/investigations/gene_contacts/scale.md](../../research/investigations/gene_contacts/scale.md)
- [research/investigations/discordance/cores.md](../../research/investigations/discordance/cores.md)
- [research/reviews/synthesis_mechanism/evidence.md](../../research/reviews/synthesis_mechanism/evidence.md)

## 26 · Two decisions for Cole, Jai and the lab

Ferguson Lab  /  UC San Diego

For Jai, the source index links each comparison to the original plots, numeric rows and analysis code. Start with the 2E export if the layout has changed. Second, choose whether to prioritize matched-state measurements with separate DNA forms. The aim is to distinguish a bulk mixture effect from a persistent change within comparable states.

These are decisions for the lab. The recommendations here are provisional.

- [research/synthesis/papers.md](../../research/synthesis/papers.md)
- [research/SYNTHESIS.md](../../research/SYNTHESIS.md)
- [research/FABLE_FINAL.md](../../research/FABLE_FINAL.md)

## 27 · EM-seq confirms the local contrast in total modification

gene_contacts  /  chemistry_check · random, paired_genes, top

Use the same positions in both assays and give genes equal weight. Entries are adult mutant minus control percentage points of modified CG. Intervals use chromosome omissions. All four sex-by-batch EM contrasts are positive. The matched-site evoC estimate is somewhat larger.

The mice are identical across deep EM-seq and evoC. This checks measurement only. It supplies no second estimate of the hydroxymethylated share.

- [research/investigations/gene_contacts/chemistry_check.md](../../research/investigations/gene_contacts/chemistry_check.md)
- [research/investigations/gene_contacts/results/chemistry_check.tsv](../../research/investigations/gene_contacts/results/chemistry_check.tsv)
- [research/investigations/gene_contacts/code/chemistry_contrasts.py](../../research/investigations/gene_contacts/code/chemistry_contrasts.py)
- [research/investigations/cohorts/README.md](../../research/investigations/cohorts/README.md)

## 28 · Accessible comparison sites almost erase the peak gap

synthesis_gene_check  /  geography · ATAC

Entries are adult changes in 5hmCG as a percentage of all CGs, in points. Compare unrestricted and ATAC-only estimates in exactly the same genes. The outside effect moves almost two points while the inside effect moves about 0.01. The restricted difference has a chromosome interval of −0.10 to +0.34.

Mutant measurements can help define ATAC peaks. Conditioning on accessibility after deletion can select on the response itself. This is a sensitivity check.

- [research/reviews/synthesis_gene_check/README.md](../../research/reviews/synthesis_gene_check/README.md)
- [research/reviews/synthesis_gene_check/methods.md](../../research/reviews/synthesis_gene_check/methods.md)
- [research/reviews/synthesis_gene_check/results/geography.tsv](../../research/reviews/synthesis_gene_check/results/geography.tsv)
- [research/investigations/discordance/chemistry.md](../../research/investigations/discordance/chemistry.md)

## 29 · Which Hi-C pairs enter Figure 7H?

synthesis_contacts  /  checks · F7H

Separate pairs called only in controls, only in mutants and in both. Each row counts lower mutant ratios among eligible pairs. The nearly deterministic first two rows have opposite directions. The union depends on their relative sizes.

Even the both-called subset is selected. The old FitHiC2 bias handling was repaired. This remaining issue concerns interpretation of detection, not the old code.

- [research/reviews/synthesis_contacts/versions.md](../../research/reviews/synthesis_contacts/versions.md)
- [research/reviews/synthesis_contacts/checks/F7H.tsv](../../research/reviews/synthesis_contacts/checks/F7H.tsv)
- [research/reviews/synthesis_contacts/data/lab/F7H.csv.gz](../../research/reviews/synthesis_contacts/data/lab/F7H.csv.gz)
- [research/reviews/synthesis_contacts/code/versions.py](../../research/reviews/synthesis_contacts/code/versions.py)
- [research/reviews/synthesis_contacts/README.md](../../research/reviews/synthesis_contacts/README.md)

## 30 · The RNA call count depends on sample size and cutoff

final  /  rna · rna_comparison A–B

At q < .05 alone, all modeled genes give 1,099 early versus 1,543 adult. Equalizing sample size gives an adult median of 984. The figure legend also requires a 1.5-fold estimate. Read the middle row. At both thresholds adult counts exceed early in 20 of 21 subsets, with 565–650 adult calls. The lower row formally tests the fold threshold, a different null.

Subsets overlap and individual cohorts differ. More discoveries alone cannot establish age-dependent change for any gene.

- [research/reviews/final/rna/rna_comparison.pdf](../../research/reviews/final/rna/rna_comparison.pdf)
- [research/reviews/final/rna/README.md](../../research/reviews/final/rna/README.md)
- [research/reviews/final/rna/call_summary.tsv](../../research/reviews/final/rna/call_summary.tsv)
- [research/reviews/final/rna/plot.py](../../research/reviews/final/rna/plot.py)
- [research/reviews/final/rna/equal_n.tsv](../../research/reviews/final/rna/equal_n.tsv)
- [research/reviews/final/rna/cross_products.tsv](../../research/reviews/final/rna/cross_products.tsv)
- [research/FABLE_FINAL.md](../../research/FABLE_FINAL.md)

