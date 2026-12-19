<!-- research/OPUS_REPORT.md -->
# Opus 5.5 continuation: where H2AK119ub goes, and how the lab's scale shapes the answer

Claude Opus 5.5 took over from Astra at 09:54 UTC on December 19, 2026, with Claude Fable 5.2 as advisor. Session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`. Astra's record (README, FINDINGS, STATUS, CONTINUATION, memory) is unchanged apart from one pointer line in README. Every Opus test is in [memory/hypotheses.md, section "Opus 5.5 overnight continuation"](memory/hypotheses.md): O1–O3, with predictions recorded before outcomes and all later revisions. Operational state: [OPUS_HANDOFF.md](OPUS_HANDOFF.md). Rerun guide: [investigations/ub_composition/REPRODUCE.md](investigations/ub_composition/REPRODUCE.md).

## The short version

1. **The lab's percentile normalization is not a neutral reference, and it shifts every mutant library.** For each mark, every plotted track has exactly the same 99th percentile of 50 bp bins (H2AK119ub 8.49, H3K27ac 33.71, H3K27me3 25.08), so the percentile rule produced them. When Bap1 loss changes the strongest bins, each mutant library moves by one factor relative to sequencing depth (log2, mean of date-paired values):
   - **H2AK119ub −0.28** (dates −0.30, −0.44, −0.17, −0.20). Most of this comes from gained peaks entering the top percentile.
   - **H3K27ac +0.16** (−0.04, +0.35, +0.16).
   - **H3K27me3 +0.24** (+0.37, +0.16, +0.17).
   - ATAC tracks were not normalized this way (+0.01).

   Each shift runs opposite to the change at the mark's strongest peaks. On the H2AK119ub scale every class without gains appears to lose, including chromatin with no mark at all. The script also differs from the Methods text. Three independent recomputations agree. [Evidence](investigations/ub_composition/README.md) · [Trace](investigations/ub_composition/lab_trace/README.md) · [Red team](reviews/opus_redteam/README.md).
2. **Relative to library depth, Bap1 loss moves H2AK119ub toward active regulatory elements and their surrounding kilobases, in proportion to element activity.**
   - Control active sites gain +0.33 log2, positive on all four adult collection dates.
   - The gain rises with the element's control H3K27ac (+0.08 to +0.46 across deciles, held-out dates). The H3K27ac loss there deepens in parallel.
   - The gain is nucleosomal, holds in every fragment-length class and extends 1–2 kb beyond accessible summits.
   - About half of it is present at P12. It does not precede the H3K27ac loss: P12 already shows 46% of the adult H2AK119ub gain and 33% of the H3K27ac loss at the same elements.
3. **Quiet chromatin far from activity loses H2AK119ub share in a reproducible, H2AK119ub-specific megabase pattern.**
   - 1 Mb maps agree between single collection dates at r 0.91–0.96, and still at r 0.92–0.96 when only intergenic quiet DNA is used.
   - Losses are strongest in the B compartment and at chemosensory gene clusters, which map poorly.
   - H3K27me1 from other animals moves the opposite way (r −0.60).
   - *Exploratory:* genes in megabases where quiet DNA gains share lose more nuclear RNA. The slope is −0.15 (SE 0.04) for the intergenic-only map and −0.33 for the gene-body map, after adjusting for local peak density, compartment and the gene's own peak changes. Part of this is the gene-body phenotype the lab already reported.
4. **Whether H3K27me3 domains specifically lose H2AK119ub is unresolved. It depends on whether quiet-chromatin reads count as H2AK119ub signal or as background.**
   - If quiet reads are signal (dilution null), domains change like all quiet chromatin (−0.001; date interval −0.05 to +0.05).
   - Against quiet chromatin of equal control density, domains fall −0.33 to −0.38.
   - If quiet reads are background (signal-fraction null), domains fall −0.57 (6/6 pairs).
   - The same share method detects the published domain depletion in Conway et al.'s Bap1-KO ESCs (−0.44).
   - The Hox clusters lose H2AK119ub on every adult date and at P12, with no detectable Hox derepression.

   RING1B changes follow how enriched each class is in controls. A limiting PRC1 pool and a weaker immunoprecipitation in mutant libraries both predict that pattern, so it cannot count against the lab's model. After that scaling, Hox (−0.34) and DiffBind-down sites (−0.20) still lose RING1B, while gained H2AK119ub sites gain it (+0.40, 4/4 pairs). That last result is consistent with the manuscript's Figure S2E.
5. **The absolute amount of H2AK119ub per nucleus is unknown.** E. coli carry-over reads gave mutant minus control +0.23 log2 for H2AK119ub (95% CI −0.08 to +0.53). They gave −0.29 and −0.30 for H3K27me1, the control mark collected on other dates. Either input per reaction differs between genotypes or H3K27me1 itself changed. Either way the carry-over cannot calibrate. The single unquantified immunoblot cannot decide either.

## Why this question

The lab's model puts H2AK119ub accumulation at active enhancers first and explains heterochromatic H2AK119ub loss by redistribution of a limited PRC1 pool. Every analysis behind it uses a relative scale, and on a relative scale any gain must appear as a loss elsewhere. I asked whether the heterochromatic loss is specific or the counterpart of the euchromatic gains. In ESCs, spike-in calibrated studies found a genome-wide rise in which Polycomb domains rose least (Fursova et al. 2021, [Genes Dev](https://doi.org/10.1101/gad.347005.120); Conway et al. 2021, [Mol Cell](https://doi.org/10.1016/j.molcel.2021.06.020)). Astra's audit had not examined whole-library composition or the lab's normalization.

## Main figure

![H2AK119ub composition](investigations/ub_composition/figures/ub_composition_main.png)

[PDF](investigations/ub_composition/figures/ub_composition_main.pdf) · [Code](investigations/ub_composition/code/figure_main.py) · [Panel D data](investigations/ub_composition/results/figure_panelD.tsv).
- **A.** Class effects on the depth scale and the lab's scale; dots are the four collection dates.
- **B.** Quiet chromatin by distance to the nearest control H3K27ac peak.
- **C.** Domains minus each comparator, read from the underlying tables.
- **D.** Activity scaling at control H3K27ac elements. Each element's level comes from one H3K27ac collection date and its H3K27ac change from the others.

## Findings in detail

Methods, tables, every check and the agents' reports are in [the investigation README](investigations/ub_composition/README.md). All values are log2 mutant/control unless stated.

| Result | Value | Evidence level |
|---|---|---|
| Lab-scale offset, H2AK119ub | −0.276 (dates −0.299, −0.435, −0.170, −0.200) | Verified three times |
| Lab-scale offsets, H3K27ac / H3K27me3 / ATAC | +0.155 / +0.236 / +0.010, date-paired; identical p99 within each of the first two | Traced |
| H2AK119ub share at control active sites | +0.33 (4/4 dates) | Strongly supported, relative |
| Gain by control H3K27ac decile | +0.08 → +0.46 (held-out); +0.06 → +0.74 pooled ratio | Survives adversarial checks |
| Quiet chromatin with distance from activity | +0.36 (5–10 kb) → −0.29 (>500 kb) | Strongly supported, relative |
| 1 Mb quiet map | between dates r 0.91–0.96; intergenic-only 0.92–0.96; residual after density 0.89–0.97 | Strongly supported; loss tail mappability-sensitive |
| Map–RNA slope (intergenic map, full covariates) | −0.15 (SE 0.04), 4,946 genes | Exploratory; cohort-level association |
| Domains minus comparator | −0.57 to +0.21 by comparator and null | Unresolved; comparator and null dependence established |
| Replicated domain-specific loss beyond count-matched quiet windows | about 1% of domain fragments | Supported under the dilution null |
| Hox, H2AK119ub | loses on every adult date; P12 −0.45; no Hox RNA in either genotype | Supported |
| RING1B after signal-fraction scaling: domains / Hox / ub-down / ub-up | −0.05 / −0.34 / −0.20 / +0.40 | Supported for Hox, down, up; two of four mutant libraries carry most raw difference |
| E. coli calibration, H2AK119ub / H3K27me1 | +0.23 (CI −0.08, +0.53) / −0.29, −0.30 | Fails as calibration |
| P12 share of adult ub gain / ac loss at canonical elements | 46% / 33% | Supported, two ages only |

## What this changes in the lab's interpretation

* **Figure 1 (H2AK119ub).** The heterochromatin (1J/1K) and gene-body (1M/1N) decreases are measured on a scale that lowers every mutant library by about 0.28. On the depth scale those classes fall by 0.16–0.21. That decrease is at least partly forced by the gains through the denominator. A specific per-nucleus loss is not established except at a small set of domains, notably the Hox clusters. The gain at active sites (1G/1H) is real on the depth scale and nearly vanishes at class level on the lab scale (+0.06).
* **"Neurons redistribute rather than accumulate."** Not established either way. Neither the blot nor the E. coli carry-over can resolve a change this size.
* **Reciprocal changes in H3K27ac and H3K27me3 (Figures 2–3).** These tracks carry offsets of about +0.16 and +0.24 in mutants, so changes away from the strongest peaks look more positive on the lab scale than on the depth scale. Directions mostly survive; magnitudes depend on the scale:

  | Measure | Lab scale | Depth scale |
  |---|---:|---:|
  | H3K27me3 gain at active chromatin | +0.84 | +0.62 |
  | H3K27me3 change at its own domains | −0.04 | −0.25 |
  | H3K27ac change at active sites | −0.04 | −0.23 |

* **Limiting PRC1 pool.** RING1B is consistent with it but does not distinguish it from a weaker mutant IP. Hox and DiffBind-down sites lose RING1B beyond the scaling, and gained H2AK119ub sites gain it.
* **What survives.** H2AK119ub moves toward active elements in proportion to their activity. H3K27ac falls at the same elements, and both changes are present by P12. The Hox clusters lose H2AK119ub and RING1B. Quiet chromatin has a reproducible regional H2AK119ub response that tracks compartment and transcription.

## Assessment of Astra's main claims (my judgment; not tested by new analysis)

* **Matched DNA split (higher H3K4me3/RING1B vs lower H3K27ac groups).** The descriptive result is carefully supported. The two groups, however, are defined by post-deletion chromatin changes that are established determinants of DNA methylation. H3K4me3 and CxxC-domain occupancy (KDM2B–PRC1.1, CFP1) go with unmethylated CpGs. Enhancer decommissioning goes with methylation gain. A DNA divergence between such groups is expected once the chromatin diverges. It shows that the size of the H2AK119ub gain does not decide the DNA outcome. It does not isolate a BAP1-specific DNA mechanism. Astra's own wording, "markers of the response, without causal order", is appropriate. Finding 2 adds that the H2AK119ub gain itself tracks element activity.
* **Strand result.** Astra's proportional-attenuation model explains most of the aggregate slope change (residual −0.161 [−0.384, +0.061]). Individual CpGs agree weakly between assays (r 0.07), and the two assays share the same 24 mice. I would treat it as exploratory and probably secondary to reduced progress of de novo methylation.
* **Correction register.** High value: Hi-C 1C/2E backgrounds, the §74 odds ratio, the §26 TET comparison and the binomial DMR variance. The normalization result belongs to the same family: a reference choice built into the analysis changes the apparent biology.

## Which claim most deserves independent review

**The normalization result (finding 1).** It bears on how the manuscript's Figure 1 and the reciprocal framing in Figures 2–3 should be read. A lab member can check it in an hour from the script and the plotted tracks. The 6 v 6 Figure 1J/1M/1N notebooks were not on EC2, so the lab-scale effects here are reimplementations. The decisive experiment is a calibrated measurement of total H2AK119ub per nucleus.

## Next tests

1. **Spike-in calibrated CUT&RUN on counted nuclei,** with replicate tubes per animal, or quantitative H2AK119ub/H2A mass spectrometry. Either decides the absolute scale. Use the same tubes for a control mark.
2. **An IgG or no-antibody CUT&RUN** from the same preparations, which would settle the signal-versus-background question behind finding 4.
3. **Recompute the Figure 1–3 differential panels** with library-size or TMM normalization. Show the change in unmarked chromatin beside every heterochromatin panel.
4. **Confirm the genotype of H2AK119ubLateCtrl3,** which carries Cre transgene reads at mutant levels but has control-like chromatin.
5. **For finding 3,** examine H3K9me3 or lamina profiles at the chemosensory clusters, and test the map–RNA association in an independent cohort.
6. **If genetic background matters elsewhere,** call known 129/FVB SNPs on full-depth BAMs. The red team's mismatch screen suggests segregating non-B6 blocks, including chr8 30–43 Mb in most controls. This is unconfirmed.

## Advice and process

Fable 5.2 was consulted at takeover, after the first numbers, after the O3 results, after the red team, and before finalizing. Its corrections withdrew three of my statements: "ESC prediction failed", "the non-gaining genome moves as a block" and "the percentile scale is least compatible with the E. coli estimate". It also reframed finding 4 from "little evidence" to "unresolved". An adversarial red-team agent withdrew two more supporting arguments: "matched in quiet chromatin" and the immunoblot clause. Several delegated agents reported that their own advisor calls were rate-limited, so their work had no separate Fable review. Seven delegated agents produced the [folder reports](investigations/ub_composition/).
