<!-- research/OPUS_REPORT.md -->
# Opus 5.5 continuation: where H2AK119ub goes, and how the lab's scale shapes the answer

**Draft, being updated.** Claude Opus 5.5 took over from Astra at 09:54 UTC on December 19, 2026, with Claude Fable 5.2 as advisor. Session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`. Astra's record (README, FINDINGS, STATUS, CONTINUATION, memory) is unchanged. Every Opus test, with predictions recorded before outcomes and all later revisions, is in [memory/hypotheses.md, section "Opus 5.5 overnight continuation"](memory/hypotheses.md). Operational state: [OPUS_HANDOFF.md](OPUS_HANDOFF.md).

## The short version

1. **The lab's percentile normalization is not a neutral reference.** It equalizes the 99th percentile of 50 bp bins across libraries. When Bap1 loss changes the strongest bins, every mutant library shifts by one factor:
   - **H2AK119ub: −0.28 log2.** The per-date range is −0.17 to −0.44. The factor was verified from the script, from the plotted tracks and by an adversarial reimplementation. Most of it comes from gained peaks entering the top percentile.
   - **Other plotted tracks:** H3K27ac +0.20, H3K27me3 +0.22, ATAC about 0. In each mark the shift runs opposite to the change at the strongest peaks.

   On the percentile scale every H2AK119ub class without gains appears to lose, including chromatin carrying no mark. The heterochromatic "loss" in the manuscript's Figure 1 is therefore partly a property of the scale. The script also differs from the Methods text. [Evidence](investigations/ub_composition/README.md) · [Trace](investigations/ub_composition/lab_trace/README.md) · [Red team](reviews/opus_redteam/README.md).
2. **Bap1 loss moves H2AK119ub toward active regulatory elements and their surrounding kilobases, in proportion to element activity.** This is measured relative to library depth.
   - Control active sites gain +0.33 log2, positive on all four adult collection dates.
   - The gain rises with control H3K27ac level (+0.06 to +0.44 across deciles).
   - It holds within every fragment-length class and extends 1–2 kb beyond accessible summits.
   - It is about half its adult size at P12.
   - Quiet chromatin far from activity loses share. Its megabase pattern is reproducible between collection dates (r 0.91–0.96) and specific to H2AK119ub.
3. **There is little evidence that H3K27me3 domains as a class lose H2AK119ub or RING1B specifically.**
   - Compared with other non-gaining chromatin, the H2AK119ub answer depends on the comparator, from about −0.4 to +0.2 log2.
   - Domain-specific H2AK119ub loss that replicates on held-out dates covers about 1% of domain fragments.
   - RING1B changes follow how enriched each class is in controls, the pattern a lower signal fraction in mutant libraries produces. After that scaling, domains lose essentially nothing (−0.05).
   - The exception is the **Hox clusters** and DiffBind-down sites, which lose both H2AK119ub and RING1B beyond these scalings, already at P12 for H2AK119ub.
   - The same share method detects the published domain-specific depletion in Conway et al.'s Bap1-KO ESCs (−0.44).
4. **The absolute amount of H2AK119ub per nucleus remains unknown.** E. coli carry-over reads gave mutant minus control +0.23 log2 (95% CI −0.08 to +0.53), too variable between tubes to decide. Per date, that estimate sits on average +0.50 above the lab scale. Under its untested assumptions (equal carry-over and nuclei input within a date), the percentile scale is the least compatible with it. The single unquantified immunoblot cannot decide either way.
5. **The H2AK119ub gain does not precede the H3K27ac loss at the two measured ages.** At about 3,650 elements with both adult changes, P12 already shows 46% of the adult ub gain and 33% of the ac loss. [Temporal order](investigations/temporal_order/).

## Why this question

The lab's model puts H2AK119ub accumulation at active enhancers first, and explains heterochromatic H2AK119ub loss by redistribution of a limited PRC1 pool. Every analysis behind the model uses a relative scale, and on a relative scale any gain must appear as a loss elsewhere. I asked whether the heterochromatic loss is specific or whether it is the counterpart of the euchromatic gains. In ESCs, spike-in calibrated studies found the opposite of redistribution: a genome-wide rise in which Polycomb domains rose least (Fursova et al. 2021, [Genes Dev](https://doi.org/10.1101/gad.347005.120); Conway et al. 2021, [Mol Cell](https://doi.org/10.1016/j.molcel.2021.06.020)). Astra's audit had not examined whole-library composition or the lab's normalization.

## Main figure

![H2AK119ub composition](investigations/ub_composition/figures/ub_composition_main.png)

[PDF](investigations/ub_composition/figures/ub_composition_main.pdf) · [Code](investigations/ub_composition/code/figure_main.py).
- **Panel A.** Class effects on the depth scale and on the lab's scale. Dots are the four collection dates.
- **Panel B.** Quiet chromatin by distance to the nearest control H3K27ac peak.
- **Panel C.** Domains minus each comparator. The local-surround row shows the range reported over dates.
- **Panel D.** Activity scaling at control H3K27ac elements.

## Findings in detail

Methods, tables, every check and the agents' reports are in [the investigation README](investigations/ub_composition/README.md). All values are log2 mutant/control unless stated.

| Result | Value | Evidence level |
|---|---|---|
| Lab-scale mutant offset, H2AK119ub | −0.276 (dates −0.299, −0.435, −0.170, −0.200) | Verified three times |
| Lab-scale offsets, H3K27ac / H3K27me3 / ATAC | +0.204 / +0.215 / +0.011 | Measured on plotted tracks, pooled; procedure for these marks not traced |
| H2AK119ub share at control active sites | +0.33 (4/4 dates) | Strongly supported, relative |
| Gain by control H3K27ac decile | +0.06 → +0.44 (held-out dates); +0.06 → +0.74 ratio of sums | Survives adversarial checks |
| Quiet chromatin with distance from activity | +0.36 (5–10 kb) → −0.29 (>500 kb), 4/4 dates per stratum beyond 50 kb | Strongly supported, relative |
| 1 Mb quiet map | r 0.91–0.96 between dates; residuals after density and other-mark proxies r 0.94–0.97 | Strongly supported; the loss tail lies in poorly mappable megabases |
| Domains minus comparator | about −0.4 to +0.2 by comparator | Comparator dependence established |
| Replicated domain-specific H2AK119ub loss | about 1% of domain fragments | Supported |
| RING1B at H3K27me3-only domains after signal-fraction scaling | −0.05 (2 up, 2 down) | Supported; raw −0.31 |
| Hox clusters, H2AK119ub | lose on every adult date; P12 −0.45 | Supported |
| Hox clusters / DiffBind-down sites, RING1B beyond scaling | −0.34 / −0.20, 4/4 pairs | Supported; two of four mutant libraries carry most of the raw difference |
| E. coli calibration, H2AK119ub | +0.23 (CI −0.08, +0.53) | Inconclusive; tube spread 0.38 |
| P12 share of adult ub gain / ac loss at canonical elements | 46% / 33% | Supported, two ages only |

## What this changes in the lab's interpretation

* **Figure 1 (H2AK119ub).** The heterochromatin (1J/1K) and gene-body (1M/1N) decreases are measured on a scale that lowers every mutant library by about 0.28. On the depth scale those classes fall by 0.16–0.21, a decrease at least partly forced by the gains through the denominator. A specific loss per nucleus is supported only at a small set of domains, notably the Hox clusters. The gain at active sites (1G/1H) is real on the depth scale. On the lab scale it nearly vanishes at class level (+0.06) and survives at the strongest sites.
* **"Neurons redistribute rather than accumulate."** Neither direction is established. The blot cannot resolve a 10–20% change, and the E. coli handle is too noisy.
* **The PRC1 limiting-pool explanation.** The RING1B data do not support a general depletion of PRC1 from H3K27me3 domains beyond what a lower signal fraction in mutant libraries produces. They do support specific loss at the Hox clusters and DiffBind-down sites, which is the subset the manuscript illustrates.
* **Reciprocal euchromatin/heterochromatin changes in other marks.** Measured relative to depth, the plotted H3K27ac and H3K27me3 tracks carry offsets of about +0.2 in mutants. The reported H3K27me3 gain in active chromatin (+0.84 lab scale) is smaller on the depth scale (+0.62). The H3K27ac loss at active sites (−0.04 lab scale) is larger on the depth scale (−0.23). Directions mostly survive, but magnitudes depend on the scale.
* **What survives.** H2AK119ub moves toward active elements in proportion to their activity, H3K27ac falls there, and both changes are present by P12. The Hox clusters lose H2AK119ub and RING1B.

## Assessment of Astra's main claims

* **Matched DNA split (higher H3K4me3/RING1B vs lower H3K27ac groups).** The descriptive result is carefully supported, but the groups are defined by post-deletion chromatin changes that are established determinants of DNA methylation. H3K4me3 and CxxC-domain occupancy (KDM2B–PRC1.1, CFP1) accompany unmethylated CpGs; enhancer decommissioning accompanies methylation gain. A DNA divergence between such groups is expected once the chromatin diverges. It shows that the size of the H2AK119ub gain does not decide the DNA outcome. It does not isolate a BAP1-specific DNA mechanism. Astra's own wording ("markers of the response, without causal order") is appropriate. My activity-scaling result adds that the H2AK119ub gain itself tracks element activity, so equal H2AK119ub gains may come from elements with different activity histories.
* **Strand result.** Astra's proportional-attenuation analysis explains most of the aggregate slope change (residual −0.161 [−0.384, +0.061]). Individual CpGs agree weakly between assays (r 0.07), and both assays use the same 24 mice. I would treat it as exploratory and probably secondary to reduced progress of de novo methylation, not as a distinct strand mechanism.
* **Correction register.** High value: Hi-C 1C/2E backgrounds, §74 odds ratio, §26 TET comparison, binomial DMR variance. The normalization result here belongs to the same family: a reference choice built into an analysis changes the apparent biology.

## Which claim most deserves independent review

**The normalization result (finding 1).** It bears on how the manuscript's Figure 1 and the "reciprocal" framing in Figures 2–3 should be read. A lab member can check it in an hour from the script and the plotted tracks. The 6 v 6 Figure 1J/1M/1N notebooks were not on EC2, so the lab-scale effects here are reimplementations. The decisive experiment is a calibrated measurement of total H2AK119ub per nucleus.

## Next tests

1. Spike-in calibrated CUT&RUN on counted nuclei with replicate tubes per animal, or quantitative H2AK119ub/H2A mass spectrometry. Either decides the absolute scale; the carry-over E. coli is too variable between tubes.
2. An IgG or no-antibody CUT&RUN from the same preparations.
3. Recompute the Figure 1 volcanoes with library-size or TMM normalization. Show the change in unmarked chromatin beside every heterochromatin panel.
4. Confirm the genotype of H2AK119ubLateCtrl3, which carries Cre transgene reads at mutant levels but has control-like chromatin.
5. If the colony's genetic background matters for other analyses: call known 129/FVB SNPs on full-depth BAMs. The red team's mismatch screen suggests segregating non-B6 blocks, including chr8 30–43 Mb in most controls. It is unconfirmed.

## Advice and process

Fable 5.2 was consulted at takeover, after the first numbers, after the O3 results, and before finalizing. Its corrections withdrew two of my statements: the "ESC prediction failed" and "non-gaining genome moves as a block". Several delegated agents reported that their own advisor calls were rate-limited; their work had no separate Fable review. An adversarial red-team agent then tested the three main claims and withdrew two supporting arguments: "matched in quiet chromatin" and the immunoblot clause. [Agent reports](investigations/ub_composition/) · [Red team](reviews/opus_redteam/README.md).
