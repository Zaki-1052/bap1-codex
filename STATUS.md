<!-- research/STATUS.md -->
# Investigation status

Updated 2026-12-18 19:34 UTC. Active primary thread `01a2892e-247f-7590-a929-97837dfa3737`. Monday night Pacific is a review point. [Findings](FINDINGS.md) · [Latest experiments](memory/hypotheses.md) · [Recovery](CONTINUATION.md)

**Slack and web access are restored.** The 18:46–18:52 UTC token errors ended after Zara's refresh and restart. Verified DM and seven threads at 19:23 UTC. Zara [supplied adult counts](memory/communications.md) under repos/quant_CG_adult. The optional 260812 experiment identity question remains open. No further non-CG data requested. Free disk about 92 GiB. Maintain 40–50 GiB free.

**Results.** [The same early DNA response has two different adult outcomes](investigations/progression/README.md) depending on activity in normal granule cells. [The age comparison](investigations/progression/age.md) separates modified CG abundance and composition. [A model check](investigations/assay_model/README.md) materially reduces estimated P12 hit counts. [TET correction](reviews/tet_legacy/README.md) · [RNA verification](reviews/rna/README.md) · [Recent independent critique](reviews/long_genes/assessment.md). The 25 kb molecular and contact results and long-gene RNA profiles are ready for synthesis. The [Eomes evidence](investigations/cell_identity/README.md) passed [primary source checks](reviews/cell_identity/README.md).

**Five active primary jobs.** Restart verified as necessary from stationary scratch writes and missing sessions. Previous complete outputs pass hash checks before reuse. These cells own their shell sessions. Use functions.wait on their JS cells, see [recovery procedure](CONTINUATION.md). Earlier job lists are historical.

| Study | Cell | First shell | Log and index |
|---|---|---|---|
| Adult H3K27ac | g11:9 | 6886 | [run](logs/ac_resume_part1.log) · [index](logs/ac_resume_status.tsv) |
| Adult H3K27me1 | g11:10 | 71250 | [run](logs/me1_resume_part1.log) · [index](logs/me1_resume_status.tsv) |
| Adult H3K4me3 | g11:11 | 9292 | [run](logs/k4_resume_part1.log) · [index](logs/k4_resume_status.tsv) |
| Adult H2AK119ub | g11:12 | 35597 | [run](logs/ub_resume_part1.log) · [index](logs/ub_resume_status.tsv) |
| Frank normal H3K27ac | g11:13 | 94339 | [run](logs/frank_resume_part1.log) · [index](logs/frank_resume_status.tsv) |

[Delegates](memory/delegates.md) for Polycomb, perturbation RNA and TET are active again. The [specific questions](PLAN.md) and [current test record](memory/hypotheses.md) motivate tests of physical colocalization of opposing DNA effects across independent batches, Ring1B gains, gene-versus-regulatory changes and constraints from normal cell-type mixtures.

**Additional work.** The five long-running job tables above are the launch records. The latest process IDs are in the linked indices. 143 affected H3K27ac and H3K4me3 at 19:25, both resumed. The final Frank library finished transfer and passed MD5. Its alignment is in progress. Session 51462 [audits the adult count export](logs/adult_release_comparison.log). Do not consume partial NPZs. The earlier strict pipeline stopped as intended. The [independent QC check](investigations/counts/results/source_check.tsv) reproduces all eight late-output totals exactly and confirms a small, real difference from run-5 confined to batch 1. The [count plan](investigations/counts/plan.md) governs new analyses. [Adult peak pilot](logs/adult_region_pilot.log) matches all chr1 peak effects. The gene analysis differs slightly. The five primary long jobs and three delegates remain active.

[Same dyad tests](investigations/dyads/predictions.md) and [independent critique](reviews/dyads/assessment.md) are complete through matched baseline distributions. Conditioning on modification amounts strongly attenuates the center to flank contrast. The [189 direct comparisons](reviews/dyads/README.md) agree. [External Dnmt3a](investigations/ring_dna/predictions.md) verified 11,090,228 common CpGs in all eight Gu cortical neuron and 16 Ferguson Lab profiles. RING1B, matched within-region and resolution tests are next. The two results in [the manuscript check](reviews/merged_genes/README.md) and [early DNA](investigations/progression/README.md) matter for interpretation.
