# Review - Opus Audit - Astra Unreviewed - Definitions

Source file: research/reviews/opus_audit/astra_unreviewed/definitions.md
# Estimator definitions written before any recomputation

Written 2026-12-19 by the `astra_unreviewed` audit delegate (file mtime 19:36:33Z, before the first recomputation at 19:37:13Z; the header originally misstated the time as 19:52), from the study READMEs and methods only. No study `.py` file, `effects.tsv*`, `pools.tsv*` or `paired.tsv` had been opened at this point.

**Already seen before writing.** `inside_genes/results/four_rna_check.tsv` was viewed during orientation, so the −0.126 RNA check is blind to the implementation but not to the result. The headline values in each README were also read.

**Depth labels used throughout.**
- **L1:** recomputed from the study's intermediate tables (per-window or per-gene measurements and saved weights) with my own code. This tests only the final reduction.
- **L2:** recomputed from retained primary data: integer evoC counts in `work/retained/quant/{P12,adult}`, RNA BAMs, GEO CG arrays and similar.

## four_dna

- **Unit:** 4,752 adult H2AK119ub-gain summits (H3K27ac present, H3K27me3 absent in the control annotation).
- **Window:** 4,001 bp, from −2,000 to +2,000 bp around the summit.
- **Groups:** median splits of the adult mutant-minus-control change in H3K27me1 and in H3K36me2.
  - Concordant: highM_highK − lowM_lowK.
  - Discordant: lowM_highK − highM_lowK.
- **DNA measure:** per pool, average each common dyad's percentage within the window. The denominator is num_modC + num_C. T counts all modified calls, M is 5mCG, H is 5hmCG. Weight windows within each arm.
- **Two weight families:**
  - "original": balances histone and chromatin covariates.
  - "dna": additionally balances P12 and adult control T and H using one suffix/batch of controls. It is evaluated in the other suffix/batch and the roles are then swapped.
- **Adult effect:** the average of the four sex-by-batch mutant-minus-control differences, using weights trained on the other batch.
- **Headline claims:**
  - concordant 5hmCG +1.12 [0.78, 1.46] and total +1.19 at 4,752 windows (which weight family is not stated plainly; I compute both);
  - P12 concordant H +0.05;
  - distant gene-body discordant 5mCG +0.99 and 5hmCG −0.52 (731 genes).
- **Intervals:** delete-one-autosome jackknife, t with 18 df.

## RNA difference of −0.126 (inside_genes/four_rna_check; four_dna methods)

- **Population:** 760 expressed genes (one nominated summit each), with the gene-panel "original" weights averaged over rotations.
- **Score:** log2(normalized count + 0.5) per RNA library.
  - Adult: libraries 3, 5, 6 and 7 per genotype are reserved for the outcome, because indices 1, 2 and 4 supplied control RNA for the weights.
  - P11/P12: all early pairs.
- **Effect:** library scores regressed on genotype plus age/sex/collection strata.
- **Values:** discordant arm contrast adult −0.225, P11/P12 −0.099, difference −0.126.

## inside_genes

- **Unit:** 1,352 expressed long genes. Each has 25 kb interior blocks with the highest and lowest adult H3K36me2 change, chosen by 36 pair assignments: two pairs select, two give the control baseline, two check.
- **DNA measure:** per block and pool, the mean over common dyads.
- **Share:** 100·H/(M+H), computed per block and pool from the separately averaged H and M.
- **Effect:** adult mutant-minus-control of (high block − low block), averaged over genes with weights and over assignments.
- **Headlines:**
  - share +0.180 [0.089, 0.271];
  - total −0.042;
  - 5hmCG +0.082;
  - gene counts 794/558 for the share;
  - batch 1 +0.185 and batch 2 +0.175 for the share.

## local_rna (tile follow-up)

- **Population:** split "11" (selection on P12 suffix 1 and adult batch 1 controls) normal-gain tiles from `acquisition/results/windows.parquet`.
- **Subset:** distal; outside tested RING1B peaks; dual flag (K4 and RING1B up); no GENCODE M25 gene body within ±2 kb. n = 541.
- **Zero RNA:**
  - zero core fragments in all 14 libraries: 308/541;
  - zero aligned bases across the whole 4 kb (16 × 250 bp bins, both strands) in all 14: 170/541.
- **DNA:** held-out adult total effect `total_adult11` (batch 2 mutant − control).
  - Mean −6.96 (zero core) vs −8.02 (any core).
  - −7.00 for the 170 zero-4 kb tiles.
  - Contribution = sum over the subset / sum over all 541: 53.4% (zero core), 29.7% (zero 4 kb).

## cerebellar_dnmt (GSE67292, 2 flox vs 2 Nestin-Cre Dnmt3a)

- **Grid:** lab common CpGs, 500 bp windows with ≥5 shared CpGs.
- **Labels:** normal gain / stable / loss from the lab P12 → adult control change (≥20, |Δ| ≤5, ≤−20) in four screens (P12 suffix × adult batch control pairs).
- **Per library:** T = protected/total per strand, averaged within dyad, then over observed dyads (equal dyad weight).
- **Effect:** mean of the two deletion libraries − mean of the two flox libraries, averaged over the four screens.
- **Headlines:**
  - gain −34.60;
  - stable −3.72;
  - library means gain 58.83 / 56.94 / 23.03 / 23.53;
  - paired-strand A slope, deletion − control, −5.51 [−9.61, −1.40].
- **Paired-strand slope:** per library, OLS of (plus − minus protected %) at dyads with both strands, on an intercept plus six forward-minus-reverse scores (A, B, TM, D1, A21, TM21).

## nsd_check

- **Units:** 100 × mean deposited score at windows; equal weight per strand, then dyad, then window.
- **Complete-window rule:** every original lab dyad must be encoded on both strands in both tracks.
- **Headlines:**
  - normal gain −1.62 on 74,104 windows (first assignment);
  - normal loss +1.91;
  - KR −2.64, Ac −1.28;
  - KR − Ac −1.36 [−2.08, −0.63].

## asymmetry

- **Units:** distal atlas centers with left and right arms at each distance band.
- **Split correlation:** the correlation across centers of the signed right-minus-left H2AK119ub change, computed in two disjoint library splits. Headlines: 0.059 (1–400 bp), 0.516 (2–5 kb), 0.927 (12.5–50 kb).
- **Oriented DNA contrast:** orient by the top fifth of |Δub asymmetry| in one split, then measure the DNA right-minus-left change in the other batch.
  - Unbalanced at 2–5 kb: +0.27 5mCG, +0.89 5hmCG; control classified-sum imbalance −8.01.
  - Balanced: −0.27 and +0.44.

## perturbation_rna

- **Common gene population:** adult exon-compatible, 7,750 genes.
- **Partial correlations:** Brd4 .139, Etv1 .018, Top1/2b −.033; difference .122 [.073, .171].
- **Direction counts:** raw Brd4 LFC ≤ −0.585 → 249/455 adult Bap1 negative.
- **Enrichment:** 27/68 vs 429/5,944 significant Bap1 decreases, with RR 4.70 under matching.
