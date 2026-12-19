<!-- research/OPUS_REPORT.md -->
# Opus 5.5 continuation: where H2AK119ub goes, and how the lab's scale shapes the answer

Claude Opus 5.5 took over from Astra at 09:54 UTC on December 19, 2026, with Claude Fable 5.2 as advisor. Session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`. I left Astra's STATUS, CONTINUATION, FINDINGS and memory files unchanged and added one pointer line to README. Every Opus test is in [memory/hypotheses.md, section "Opus 5.5 overnight continuation"](memory/hypotheses.md), with all later revisions. Predictions for O1 and O2 were recorded before their outcomes; O3 and its follow-ups were suggested by O1 results and are post hoc. Operational state: [OPUS_HANDOFF.md](OPUS_HANDOFF.md). Rerun guide: [investigations/ub_composition/REPRODUCE.md](investigations/ub_composition/REPRODUCE.md). Advice log: [reviews/opus_fable/README.md](reviews/opus_fable/README.md).

## The short version

All CUT&RUN numbers below are log2 mutant/control of a **share of each library's reads**, unless marked as the lab's percentile scale. Neither scale measures the amount per nucleus.

1. **The lab's percentile scale and the read-depth scale disagree by a factor that depends on genotype.**
   - For each mark, every plotted track has exactly the same 99th percentile of 50 bp bins: H2AK119ub 8.49, H3K27ac 33.71, H3K27me3 25.08. The percentile rule therefore produced them.
   - Relative to depth, every mutant library is shifted by one factor (mean of date-paired values, with the per-date range):
     - **H2AK119ub −0.28** (−0.17 to −0.44), confirmed by three independent recomputations. Control-defined classes account for 36–58% of it, and mutant-gained peaks entering the top percentile for the rest.
     - **H3K27ac +0.16** (−0.04 to +0.35).
     - **H3K27me3 +0.24** (+0.16 to +0.37).
     - The ATAC tracks were not normalized this way.
   - Each shift runs opposite to the change at the mark's strongest peaks.
   - **For H2AK119ub,** chromatin without gains also loses share on the depth scale (about −0.16), because the gains elsewhere force it. The lab scale makes these losses two to three times larger. It also turns the flanks of active sites and the other H2AK119ub peaks from gains into losses.
   - **The DiffBind-called peak sets keep their direction on both scales.** Gained peaks are +0.71 on the depth scale and +0.44 on the lab scale; lost peaks −0.51 and −0.79.
   - The script also differs from the Methods text.

   [Evidence](investigations/ub_composition/README.md) · [Trace](investigations/ub_composition/lab_trace/README.md) · [Red team](reviews/opus_redteam/README.md).
2. **In mutants a larger share of H2AK119ub reads falls at active regulatory elements and their surrounding kilobases, rising with the element's acetylation.**
   - Control active sites gain +0.33, positive on all four adult collection dates.
   - The gain rises from +0.08 to +0.46 across deciles of control H3K27ac, with level and change taken from different collection dates. The H3K27ac loss deepens in parallel, from −0.12 to −0.42.
   - The gain holds in every fragment-length class and extends 1–2 kb beyond accessible summits, which argues against non-specific cutting of open chromatin.
   - Cell autonomy cannot be tested: almost every element draws its accessibility mainly from granule nuclei. H3K27me1, measured in other animals, also rises with acetylation inside element bodies, but not in the surrounding kilobases.
   - At P12, at the about 3,650 elements selected for the adult pattern, the gain is 0.42–0.48 and the H3K27ac loss −0.38 to −0.45 across splits. Held-out adult values are 0.83–1.13 and −1.02 to −1.59. The two fractions (about 46% and 33%) were not compared statistically, and two ages from different animals cannot order events within cells.
3. **H3K27me3 share rises most where H2AK119ub rises. Whether Polycomb domains lose H3K27me3 or H2AK119ub per nucleus is unknown.**
   - **The scale-free result.** Within the same adult H3K27me3 libraries, active sites that gain H2AK119ub gain more H3K27me3 share than active sites without an H2AK119ub call, in all four pairs:

     | Pair | Active sites gaining H2AK119ub | Active sites without a call |
     |---|---:|---:|
     | 1 | +1.08 | +0.31 |
     | 2 | +1.33 | +0.94 |
     | 3 | +1.14 | +0.25 |
     | 4 | +0.99 | +0.40 |

     Pairs 3 and 4 were collected on 2025-04-01, which shares no date with any H2AK119ub library, so there the H2AK119ub gains were defined in other animals. This is consistent with, though not a test of, H2AK119ub-dependent PRC2 recruitment ([pair table](investigations/ub_composition/other_assays/results/class_overlay_pair_effects.tsv)).
   - **H3K27me3 share in its own domains** falls from about 34% to 29% of reads: log2 −0.24, per pair −0.25, −0.29, −0.09 and −0.32, over three dates. Against unmarked chromatin it is −0.29, and −0.21 after signal-fraction scaling. The fall holds with region sets not called from these libraries: −0.32 with the 2022 peaks, −0.34 with P12 control peaks, and −0.17 with mutant-defined peaks.
     - A share fall of this size does not show a per-nucleus loss. In Conway et al.'s ESC libraries the domain share fell −0.58 and −0.36 while the fly-calibrated domain level changed −0.12 and +0.23 ([esc_control](investigations/ub_composition/esc_control/README.md)).
     - The depth scale (−0.25) and the lab's percentile scale (−0.04) disagree. The percentile scale is anchored on domain peaks, and may be the closer of the two for this mark.
     - The fall is not concentrated in domains that lose H2AK119ub.
     - The manuscript already shows H3K27me3 following H2AK119ub at individual loci (Figures 3, 4M), and Astra found 1,897 small sub-peak increases. New here: the class-level view, the cross-animal comparison in pairs 3 and 4, and the robustness checks.
   - **H2AK119ub.** Whether H3K27me3 domains lose H2AK119ub specifically depends on the comparator:

     | Comparator | Domains minus comparator |
     |---|---:|
     | All unmarked chromatin | −0.001 |
     | Intergenic unmarked chromatin | −0.04 |
     | Unmarked gene bodies | +0.05 |
     | Same compartment and distance, A | −0.15 |
     | Same compartment and distance, B | +0.21 |
     | Unmarked chromatin of equal control density | −0.33 to −0.38 |
     | Local ±250 kb surround | +0.08 to +0.16 |

     - In controls 49% of H2AK119ub reads lie in unmarked chromatin, which is 70% of readable territory.
     - Two cerebellar IgG tracks from 2023 (provenance unconfirmed) put 69% of their reads there and are within 0.95–1.37× territory in every class. A territory-shaped background is therefore a reasonable model.
     - Background models do not settle the question. If unmarked reads are treated as pure background, domain signal per background read is the same in both genotypes (−0.004 log2). Any other background model adds an unknown ratio of background fractions between genotypes, which is the per-nucleus scale in another form.
     - Expressed instead as the domains' share of the signal pool, background models give anything from −0.57 to +0.44, depending on the fractions assumed ([O5](memory/hypotheses.md)).
     - The ESC value of −0.44 (Conway et al.'s Bap1-KO) uses the comparator on which the cerebellum gives −0.001.
   - **Hox clusters.** H2AK119ub share falls on every adult date (−0.63) and already at P12 (−0.45). Against their own ±250 kb surroundings only HoxA and HoxB still fall. RING1B falls −0.66 raw, mostly a library-wide loss of RING1B enrichment; beyond that loss it is −0.34. H3K27me3 share at Hox is unchanged (−0.07). Only two Hox genes are detected in nuclear RNA, at low, unchanged counts.
   - **RING1B.** Its share changes follow each class's enrichment in controls. A limiting PRC1 pool and a weaker mutant immunoprecipitation both predict that pattern. After scaling, gained H2AK119ub sites gain RING1B (+0.40, 4/4 pairs), consistent with the manuscript's Figure S2E.
4. **Unmarked chromatin has a reproducible, H2AK119ub-specific megabase pattern.**
   - The share rises within about 20 kb of active elements and falls with distance from them, to −0.29 beyond 500 kb.
   - 1 Mb maps agree between single collection dates (r 0.91–0.96), also when built from intergenic unmarked DNA alone (0.92–0.96).
   - Losses are strongest in the B compartment and at chemosensory gene clusters. The strongest losses lie in poorly mappable DNA, and one same-date H3K27ac pair shares them.
   - Density plus a background proxy explains 38–50% of the map. H3K27me1 from other animals moves the opposite way (r −0.60).
   - The pattern does **not** predict RNA changes independently of each gene's own changes. For genes without their own gained peak, the intergenic-map slope is −0.05 (SE 0.05).
5. **The amount of H2AK119ub per nucleus is unknown.** The E. coli carry-over reads cannot calibrate it:
   - mutant minus control was +0.23 for H2AK119ub (95% CI −0.08 to +0.53);
   - it was −0.29 and −0.30 for H3K27me1, measured on other dates, so either input per reaction differs between genotypes or H3K27me1 itself changed;
   - the single unquantified immunoblot cannot decide either.

## Why this question

The lab's model puts H2AK119ub accumulation at active enhancers first. It explains heterochromatic H2AK119ub loss by redistribution of a limited PRC1 pool. Every analysis behind it uses a relative scale, and on a relative scale any gain must appear as a loss elsewhere. I asked whether the heterochromatic loss is specific or the counterpart of the euchromatic gains.

In ESCs, spike-in calibrated studies found a genome-wide rise in which Polycomb domains rose least (Fursova et al. 2021, [Genes Dev](https://doi.org/10.1101/gad.347005.120); Conway et al. 2021, [Mol Cell](https://doi.org/10.1016/j.molcel.2021.06.020)). Astra's records describe the percentile-normalized tracks as relative but did not quantify the genotype offset or examine whole-library composition.

## Main figure

![H2AK119ub composition](investigations/ub_composition/figures/ub_composition_main.png)

[PDF](investigations/ub_composition/figures/ub_composition_main.pdf) · [Code](investigations/ub_composition/code/figure_main.py) · [Panel D data](investigations/ub_composition/results/figure_panelD.tsv).

| Panel | Shows |
|---|---|
| A | Class effects on the depth scale and on the lab's scale. Dots are the four collection dates. |
| B | Share change by distance to the nearest control H3K27ac peak, for all bins outside control H3K27me3 peaks and DiffBind H2AK119ub peaks. This includes active, flank and other control ub-peak bins at short distances. Beyond 5 kb the bins are unmarked chromatin. |
| C | Domains minus each comparator, read from the underlying tables. |
| D | Activity scaling at control H3K27ac elements. The level comes from one H3K27ac collection date and the H3K27ac change from the others. |

### Polycomb classes across assays

![Polycomb classes](investigations/ub_composition/figures/polycomb_classes.png)

[PDF](investigations/ub_composition/figures/polycomb_classes.pdf) · [Code](investigations/ub_composition/code/figure_polycomb.py) · [Data](investigations/ub_composition/results/figure_polycomb_data.tsv).
- **A–E.** Class shares by assay; dots are same-date pairs. RING1B is shown as raw shares; [other_assays/](investigations/ub_composition/other_assays/README.md) gives its signal-fraction-scaled values.
- **F.** Adult H3K27me3 domain share fall with region sets not called from the compared libraries.
- **P12 H3K27me3.** These libraries show a weak-IP pattern: quiet chromatin +0.20 while every bound class falls. After signal-fraction scaling, Hox H3K27me3 is still lower at P12 (−0.27, 4/4 pairs, −0.10 to −0.48), while adult Hox H3K27me3 is unchanged (−0.02). The cohorts differ, so recovery with age cannot be inferred ([check](investigations/ub_composition/results/hox_snr_check.tsv)).

## Findings in detail

Methods, tables, every check and the agents' reports are in [the investigation README](investigations/ub_composition/README.md). All values are log2 mutant/control unless stated.

| Result | Value | Evidence level |
|---|---|---|
| Lab-scale offset, H2AK119ub | −0.276 (dates −0.299, −0.435, −0.170, −0.200) | Verified three times |
| Lab-scale offsets, H3K27ac / H3K27me3 / ATAC | +0.155 / +0.236 / +0.010, date-paired; identical p99 within each of the first two | Traced |
| H2AK119ub share at control active sites | +0.33 (4/4 dates) | Strongly supported, relative |
| H2AK119ub gain by control H3K27ac decile | +0.08 → +0.46 (panel D, held-out) | Survives adversarial checks |
| Quiet chromatin with distance from activity | +0.36 (5–10 kb) → −0.29 (>500 kb) | Strongly supported, relative |
| 1 Mb quiet map | Between dates r 0.91–0.96; intergenic-only 0.92–0.96; residual after density 0.89–0.97 | Strongly supported; loss tail mappability-sensitive |
| Intergenic map vs RNA, genes without own gained peak | −0.05 (SE 0.05) | No independent regional association |
| Adult H3K27me3 share: domains / ub-up sites / active / quiet | −0.24 / +0.56 / +0.64 / +0.06 (domains −0.29 vs quiet, −0.21 scaled; 4 pairs, 3 dates) | Share changes robust to nulls and region sets; per-nucleus change unknown (ESC shares fall at flat calibrated levels) |
| Adult H3K27me3 share, active sites gaining H2AK119ub vs without a call | +1.14 vs +0.48 (4/4 pairs; 2025-04-01 pairs +1.14/+0.99 vs +0.25/+0.40) | Scale-free; cross-animal in 2 pairs |
| H2AK119ub domains minus comparator | −0.38 to +0.21 by comparator | Unresolved; background models reduce to the per-nucleus scale |
| Hox, H2AK119ub / RING1B / H3K27me3 (adult shares) | −0.63 / −0.66 (−0.34 scaled) / −0.07 | Supported as shares |
| RING1B after signal-fraction scaling: domains / Hox / ub-down / ub-up | −0.05 / −0.34 / −0.20 / +0.40 | Hox, down and up 4/4 pairs; two of four mutant libraries carry most of the raw difference |
| E. coli calibration, H2AK119ub / H3K27me1 | +0.23 (CI −0.08, +0.53) / −0.29, −0.30 | Fails as calibration |
| P12 share of adult ub gain / ac loss at canonical elements | 46% / 33% | Supported, two ages only |

## What this changes in the lab's interpretation

* **Figure 1 (H2AK119ub).** The Methods state that percentile normalization was applied to the tracks, the aggregate and metagene heatmaps and the edgeR/limma region quantitation behind the volcanoes (`repos/astra-sources/research/bap1-paper.md`, line 499). The lab's deepTools matrices for the ChromHMM-state and DiffBind up/down heatmaps were computed from these percentile-normalized tracks; their sample labels are `H2AK119ub{Ctrl,Mut}1–6`. Only the track version used for the 6 v 6 volcanoes is unverified, because those notebooks were not on EC2.
  - *Heterochromatin (1J/1K), my reimplementation.* On H3K27me3 regions the lab scale gives −0.45 by ratio of sums and the depth scale −0.15. Unmarked windows behave alike (−0.46 and −0.15). Against unmarked windows of equal control density, H3K27me3 regions fall 0.33–0.38 further.
  - *Gene bodies (1M/1N), my reimplementation.* The per-gene median is −0.48 on the lab scale (87% of genes negative) and −0.20 on the depth scale (68% negative). The aggregate over all gene territory is −0.31 versus −0.01. The percentile scale roughly doubles the typical decrease and makes it near-universal; it does not create it.
  - *Active sites (1G/1H).* The gain is present relative to depth. On the lab scale it nearly vanishes at class level (+0.06) but survives at the strongest sites.
  - *Specificity.* A specific per-nucleus loss at heterochromatin is not established.
* **"Neurons redistribute rather than accumulate."** Not established either way. Neither the blot nor the E. coli carry-over can resolve a change of this size.
* **H3K27me3 and H3K27ac (Figures 2–3).** These tracks carry offsets of about +0.16 and +0.24 in mutants, so changes away from the strongest peaks look more positive on the lab scale. The numbers below are pooled over libraries ([table](investigations/ub_composition/results/lab_scale_other_marks.tsv)).

  | Mark and class | Lab scale | Depth scale |
  |---|---:|---:|
  | H3K27me3 at active chromatin | +0.84 | +0.62 |
  | H3K27me3 at its own domains | −0.04 | −0.25 |
  | H3K27ac at active sites | −0.04 | −0.23 |

  Directions mostly survive. For H3K27me3 at its own domains the two scales disagree (−0.25 depth, −0.04 lab), and neither is per nucleus.
* **PRC1 and PRC2.** RING1B is consistent with a limiting PRC1 pool but cannot distinguish it from a weaker mutant immunoprecipitation. The clearest scale-free result is that H3K27me3 share rises most at active sites gaining H2AK119ub. Whether domains lose H3K27me3 per nucleus is unknown. At Hox, H3K27me3 share is unchanged while RING1B and H2AK119ub shares fall.
* **What survives.**
  - A larger share of H2AK119ub falls at active elements, rising with their activity, and H3K27ac falls at the same elements. Both changes are present by P12.
  - H3K27me3 share rises most at active sites that gain H2AK119ub.
  - In shares, the Hox clusters lose H2AK119ub and RING1B but keep H3K27me3, and Hox genes stay silent.

## What is new relative to the literature

The closest prior work is the lab's own manuscript. Beyond it, a delegated scan consulted 42 sources and opened 40, 15 of them in full ([literature/opus_novelty.md](literature/opus_novelty.md), with queries and the access level of each citation). I opened Fursova et al. 2021 myself and reanalysed Conway et al. 2021's data; I did not open the other sources.

| Finding | Status |
|---|---|
| **1. Normalization** | The principle is established: any relative normalization treats its reference set as unchanged, so a change in that set reappears as matching gains and losses elsewhere (Lovén et al. 2012; Egan et al. 2016; Reske et al. 2020). New here is the demonstration on these Bap1 data and on the lab's 99th-percentile scaling. |
| **2. Gain scaled to activity** | The manuscript already reports the categorical gain at active euchromatic sites (Figure 1G–I), as do cell-line and ESC studies (Wang et al. 2018; Campagne et al. 2019; Kolovos et al. 2020). A UCSD dissertation abstract, seen only as a search snippet, probably describes the same lab's work. No source reported a gain graded by H3K27ac level and extending over kilobases. Calibrated ESC evidence is split: Fursova et al. 2021 found smaller increases in transcribed states, while Conway et al.'s fly-calibrated libraries, reanalysed here, show active sites rising most (×4.4–4.6 against ×2.6–3.3 in quiet chromatin). Until it is calibrated, the neuronal result should be stated as a change in relative share. |
| **3. H3K27me3 and Hox** | H3K27me3 moving from Polycomb-high loci toward low-level sites after BAP1 loss is shown in ESCs and depends on PRC2.2 (Conway et al. 2021). The manuscript's Figure S2A already shows H2AK119ub and RING1B loss at Hox, with H3K27me3 tracks. Added here: quantification as shares, the P12 H2AK119ub loss, unchanged adult H3K27me3 share and absent Hox RNA. No report was found of BAP1 loss removing H2AK119ub and RING1B at Hox while H3K27me3 and silencing persist. Conway's ESC HOXA data go the other way, and the pattern resembles Polycomb repression maintained without H2Aub (Pengelly et al. 2015; Illingworth et al. 2015). |

## The manuscript's defence of its scale, answered with the measurements here

The Methods (`repos/astra-sources/research/bap1-paper.md`, line 499) give five reasons why the scaling did not produce the bidirectional changes.

| Manuscript argument | What the data here show |
|---|---|
| Scaling factors were small, "generally requiring corrections of less than 10%". | The runs were chained, so the last run's factors hide earlier ones. Its only RPKM inputs were the 2025-05-14 libraries, whose mutants were divided by 1.16–1.20 more than their same-date controls. The cumulative mutant offset relative to depth is −0.276 log2 (17%) on average and −0.435 (26%) on 2024-01-03. ([trace](investigations/ub_composition/lab_trace/README.md)) |
| Total H2Aub was unchanged on the immunoblot. | One unquantified blot cannot resolve a 17–26% difference. It also does not favour any particular normalization. ([red team](reviews/opus_redteam/README.md)) |
| A single genome-wide factor cannot produce concordant, locus-specific changes. | True for contrasts between loci within one library. But a single factor moves the genotype difference of every class by the same amount. On the H2AK119ub scale every class without gains turns negative, including chromatin with no mark. The sign of a class-level change can depend on the scale: H3K27me3 at its own domains is −0.25 relative to depth and −0.04 on the lab scale. |
| DiffBind on unnormalized BAMs recovered the same directions. | DiffBind's default library-size normalization is the depth scale used here. On it, H3K27me3-only domains (−0.165) and quiet chromatin (−0.164) fall alike. The down set is selected on decrease. Held out, a same-size bottom tail measures −0.35 beyond the block, versus −0.57 for the same-size tail of quiet windows. ([specific](investigations/ub_composition/specific/README.md)) |
| Loci that lost H2Aub also lost Ring1B (S2C); H2Aub decreases coincided with H3K27me3 decreases and H3K27ac increases (4M). | Supported at the Hox clusters and DiffBind-down sites: RING1B −0.34 and −0.20 after signal-fraction scaling, 4/4 pairs. Not supported for H3K27me3-only domains as a class (−0.05). Adult H3K27me3 share falls in domains under both nulls, consistent with 4M, although a per-nucleus loss is not established. |

## Assessment of Astra's main claims (my judgment; not tested by new analysis)

* **Matched DNA split (higher H3K4me3/RING1B vs lower H3K27ac groups).** The descriptive result is carefully supported, but the two groups are defined by post-deletion chromatin changes that are established determinants of DNA methylation:
  - H3K4me3 and CxxC-domain occupancy (KDM2B–PRC1.1, CFP1) go with unmethylated CpGs;
  - enhancer decommissioning goes with methylation gain.

  A DNA divergence between such groups is expected once the chromatin diverges. The result shows that the size of the H2AK119ub gain does not decide the DNA outcome. It does not isolate a BAP1-specific DNA mechanism. Astra's own description, "markers of the response, without established causal order", is appropriate. Finding 2 adds that the H2AK119ub gain itself tracks element activity.
* **Strand result.** Astra's proportional-attenuation model explains most of the aggregate slope change (residual −0.161 [−0.384, +0.061]). Individual CpGs agree weakly between the two assays (r 0.07), which share the same 24 mice. I would treat it as exploratory and probably secondary to reduced progress of de novo methylation.
* **Correction register.** High value: the Hi-C 1C/2E backgrounds, the §74 odds ratio, the §26 TET comparison and the binomial DMR variance. The normalization result belongs to the same family: a reference choice built into the analysis changes the apparent biology.

## Which claim most deserves independent review

**The normalization result (finding 1).**
- It bears on how the manuscript's Figure 1 and the reciprocal framing in Figures 2–3 should be read.
- A lab member can check it in an hour from the script and the plotted tracks.
- The open link is whether the submitted panels used these tracks. The 6 v 6 notebooks were not on EC2.
- The decisive experiment is a calibrated measurement of total H2AK119ub per nucleus.

## Next tests

1. **Measure H2AK119ub per H2A and H3K27me3 per H3 in the same adult nuclei preparations used for CUT&RUN.** Use targeted mass spectrometry or replicated quantitative immunoblots with a dilution series. A ratio measured within one extract does not depend on nuclei recovery, so the lab's stated objection to spike-ins does not apply. Telling 0% from +12% at a between-animal CV of about 10% needs roughly 11–12 animals per genotype. Spike-in calibrated CUT&RUN on counted nuclei, with replicate tubes and a control mark in the same tubes, is the genomic complement.
2. An IgG or no-antibody CUT&RUN processed beside each genotype's H2AK119ub libraries. It measures the shape of the background. Its amount per nucleus still needs a yield reference, such as a spike-in or the per-nucleus ratio in test 1.
3. Recompute the Figure 1–3 differential panels with library-size or TMM normalization, and show unmarked chromatin beside every heterochromatin panel.
4. Confirm the genotype of H2AK119ubLateCtrl3, which carries Cre transgene reads at mutant levels but has control-like chromatin.
5. Test whether the H3K27me3 gain follows the H2AK119ub gain site by site, with both marks measured in the same animals. For finding 4, examine H3K9me3 or lamina profiles at the chemosensory clusters.
6. Genetic background (unconfirmed). The red team's mismatch screen suggests segregating non-B6 blocks. One is chr8 30–43 Mb, which the lab's Cre artifact file already lists as the Math1-Cre haplotype block. The new observation is that it also appears in most controls. Confirm by calling known SNPs on full-depth BAMs before using it.

## Advice and process

- **Fable 5.2** was consulted seven times: at takeover, after the first numbers, after O3, after the red team, twice during consolidation, and on whether to run another test. [Advice log](reviews/opus_fable/README.md); the advisor tool keeps no transcript on disk. Its corrections withdrew five of my statements:
  - "ESC prediction failed";
  - "the non-gaining genome moves as a block";
  - "the percentile scale is least compatible with the E. coli estimate";
  - "not the diffuse ESC spread";
  - "the lab scale hides the H3K27me3 domain loss".

  It also reframed domain specificity as unresolved and asked for the intergenic-only map, the peak-selection check and the scale-free H3K27me3 comparison.
- **The red-team agent** withdrew two supporting arguments: "matched in quiet chromatin" and the immunoblot clause.
- **The fact-check agent** found mislabelled ranges and a misdescribed covariate set. My refit downgraded the map–RNA association.
- **A fresh-reader agent** read the report cold and then checked it against the evidence ([review](reviews/opus_freshread/README.md)). It warned that the report could read as "the lab's scale is wrong, depth is right" when neither scale is per nucleus. It caught a mislabelled panel B and proposed the first experiment, a per-nucleus ratio measured in the same nuclei. Its ten rewordings are applied.
- **Literature agent** ([novelty note](literature/opus_novelty.md)). Two of its web queries included the PI's surname and "UC San Diego" with general topic words. No lab data or unpublished text was sent.
- **Process incidents.** Two subagents used broad `pkill` patterns, at about 10:19 and 13:00 UTC. Neither matched a running process of mine, and every replayed step exited 0. I moved one agent's scratch files while it was still running; it re-pointed to byte-identical copies.
- **Delegated folders.** Eleven agents' folders are under [investigations/ub_composition/](investigations/ub_composition/) and [reviews/](reviews/). The ESC-control agent reported that its own advisor call was rate-limited.
