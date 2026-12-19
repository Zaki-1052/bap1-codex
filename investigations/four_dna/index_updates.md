<!-- investigations/four_dna/index_updates.md -->
# Proposed central entries

Delegate /root/four_dna, thread 01a28c88-21bb-7222-9b23-09117913090a. The [report](README.md), [design](plan.md) and [methods](methods.md) finish the four-arm DNA comparison initiated in [inside_genes](../inside_genes/predictions.md).

## Hypothesis record

Exploratory follow-up after the first four-group estimates. The lower H3K27me1, higher H3K36me2 combination relative to its converse identifies more loss of 5hmCG share in expressed genes. Test by cross-fitting controls of both DNA ages in all 288 histone assignments, using distinct DNA pools for matching and scoring. On the same 731 expressed genes with distant body sequence, the difference there is −0.74 [−1.36, −0.13] points for H as a share of typed modification, and +0.48 [0.21, 0.75] for total. Adult minus P12 differences are −0.69 [−1.27, −0.10] and +0.50 [0.22, 0.78]. Distant minus center comparisons in these genes remain imprecise. Matching on separate RNA responses after H3K36me3 attenuates the distant 5mCG and 5hmCG contrasts. This is conditional on an outcome. It cannot identify mediation. At 4,752 active H2AK119ub gains, both histone changes high versus both low separates local 5hmCG by +1.12 [0.78, 1.46]. The discordant group's center total difference is −0.13 [−1.38, 1.11]. Compare the 4,738 paired flanks and sensitivity to nearby summits in the [report](README.md). Intervals use chromosome omissions with the fitted weights held fixed. [All estimates](results/effects.tsv.gz) · [Sensitivity to isolation](results/subset_effects.tsv) · [Prior and new estimates](results/paired.tsv) · [RNA](results/rna.tsv).

## Inputs

No new external data or retained products. All raw and derivative inputs already have investigation records. If tracking the assembled DNA landmark measurements as derived inputs, use these optional rows, resolving the source paths against the research directory.

| Dataset | Stage | Assay | Source | EC2 path | Availability | Evidence |
|---|---|---|---|---|---|---|
| Bap1 landmark panel | P12 and adult | evoC CG, common dyads | work/retained/cg and work/retained/quant | /data2/codex/research/investigations/inside_genes/results/four_dna.parquet | verified windows, genes, old flanks and distant bodies | [raw checks](results/raw_check.tsv) |
| Matched near flanks | P12 and adult | evoC CG, common dyads | same counts and [tile boundaries](../polycomb/results/rebalance/flank_tiles_3_10.parquet) | /data2/codex/research/investigations/four_dna/results/tile.parquet | verified 4,752, 4,738 fully clean | [audit](logs/inputs.log) |
