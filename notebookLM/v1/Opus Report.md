# Opus Report

<!-- research/OPUS_REPORT.md -->
# Opus 5.5 continuation: where H2AK119ub goes, how the lab's scale shapes the answer, and what the closing audit found

Claude Opus 5.5 took over from Astra at 09:54 UTC on December 19, 2026, with Claude Fable 5.2 as advisor. Session `4632e8ff-15b6-45b6-9a22-f3e59eb1bde7`.

**What I changed in Astra's records.**
- I left Astra's STATUS, CONTINUATION, FINDINGS and memory/MEMORY.md unchanged.
- I added one pointer line each to [README.md](README.md) and [literature/README.md](literature/README.md), and appended rows to [manifests/inputs.tsv](manifests/inputs.tsv) and [manifests/retained_files.tsv](manifests/retained_files.tsv).
- I appended Opus sections to [memory/hypotheses.md](memory/hypotheses.md):
  - "Opus 5.5 overnight continuation" (O1–O5);
  - "Opus closing audit" (A1–A22).
- I added two new memory files:
  - [memory/opus_instructions.md](memory/opus_instructions.md), Zara's instructions verbatim;
  - [memory/pi_notes.md](memory/pi_notes.md), Cole's answers;


**Pre-registration.**
- O1 and O2: predictions were recorded before their outcomes.
- O3: suggested by O1 results, so post hoc.
- O4 and O5: checks on O1, with predictions recorded before computing.
- Closing audit (from about 16:00 UTC, at Zara's request): checks on results already seen.

**Other entry points.** Operational state is in [OPUS_HANDOFF.md](OPUS_HANDOFF.md). The audit's readable summary is [reviews/opus_audit/SUMMARY.md](reviews/opus_audit/SUMMARY.md), with its evidence register at [reviews/opus_audit/README.md](reviews/opus_audit/README.md). Rerun guide: [investigations/ub_composition/REPRODUCE.md](investigations/ub_composition/REPRODUCE.md). Advice log: [reviews/opus_fable/README.md](reviews/opus_fable/README.md).

## What changed since the 14:32 version of this report

- **H3K27me3 (finding 3 of the 14:32 version; item 9 below) is revised.** The H3K27me3 excess at active sites gaining H2AK119ub shrinks from 0.66 to about 0.4 once acetylation level and loss, H2AK119ub level and width are balanced. At equal H2AK119ub change, H3K27ac loss predicts H3K27me3 gain about equally. The "consistent with H2AK119ub-dependent PRC2 recruitment" reading is withdrawn in favour of two partly separable associations.
- **RING1B is restated.** Raw Hox and domain losses mixed two signal-fraction groups. The scaled Hox loss is not established: two of three 260810 mutants are similar in size to the control–control scatter, and a null built from three pairings cannot judge it. The robust RING1B result is a gain at H2AK119ub-gained sites. RING1B is now reported on Cole's three 260810 pairs.
- **Two claims made during the audit were withdrawn:**
  - Ctrl3 "probably heterozygous": it is Cre-positive and Bap1-intact per the PI;
  - RING1B "two mutants not deleted": unflagged PCR duplicates; deduplicated, the genotype cannot be determined.
- **Numbers corrected:**
  - gene bodies −0.23 (70% of genes negative), not −0.20 (68%);
  - H3K27ac offset +0.152, not +0.155; H3K27me3 date labels;
  - P12 fractions 45% and 33.5%;
  - the "weak-IP" sentence for P12 H3K27me3 (false);
  - panel B label;
  - the background-model range (−0.57 to about +1.7);
  - ESC exclusion (one-quarter at library level, not one-eighth).
- **Code fixes,** with old outputs kept under `superseded/`:
  - a half-pair fragment converter;
  - float32 sums;
  - held-out controls in temporal.py and a held-out H3K27ac stratifier in level_strata.py.
- **Lab analyses** carry the scale problem into specific manuscript panels: 1J/1M, 1L, 4H, the RING1B and ATAC gain:loss ratios, and the MeCP2-GST gene-body drop. There are also several text, label and method discrepancies ([audit summary](reviews/opus_audit/SUMMARY.md)).
- **Normalization stretch goal: negative.** No retrospective method recovers a calibrated global change. The lab's percentile rule recovers about 4% of it (the depth scale recovers 0% by construction).

## The short version, sorted by how each claim survives

All CUT&RUN numbers are log2 mutant/control of a **share of each library's reads** unless marked as the lab's percentile scale. Neither scale measures the amount per nucleus.

### A. Holds on every scale tested (within-library or scale-free contrasts)

1. **Within each library, H2AK119ub shifts toward active regulatory elements in proportion to their acetylation, and H3K27ac falls at the same elements.**
   - Active sites minus unmarked chromatin: +0.49, positive on all four adult collection dates (+0.29 to +0.72). This contrast does not depend on the normalization scale.
   - The absolute class change does depend on it. Active sites gain +0.33 on the depth scale (+0.31 without the Cre-positive control), but only +0.05 on the lab scale, where the class-level gain nearly vanishes and is negative on one date (2023-09-27, −0.15).
   - The gain rises from +0.08 to +0.46 across deciles of control H3K27ac, with the H3K27ac change from held-out dates. A like-for-like hold-out gives +0.07 → +0.44; using only H2AK119ub dates never used for H3K27ac gives +0.05 → +0.42, lower mainly because it drops a high-gain date.
   - H3K27ac falls from −0.12 in the lowest decile to −0.42 in decile 9 (−0.38 in the top decile).
   - The gain is nucleosomal. It peaks 1–2 kb from accessible summits and is still +0.38 at 2–3 kb, the edge of the window.
   - At about 3,650 elements selected for the adult pattern, P12 already shows 45% of the held-out adult H2AK119ub gain and 33.5% of the H3K27ac loss. Two ages from different animals cannot order events within cells.
   - DiffBind-gained H2AK119ub peaks rise on every normalization tested (+0.71 depth, +0.44 lab).
2. **H3K27me3 rises inside control active peaks (Figure 4C).** Against closure and remote references there are 13–18 gains per loss, concentrated at peaks that lose H3K27ac. The gain is regional: 5–20 kb flanks gain as much (+0.71 vs +0.69 log2 share), and against that neighbourhood, which itself carries the change, the median per-peak change is −0.05, so there is no peak-specific excess.
3. **MeCP2-GST peak gains far outnumber losses** (7,686 vs 1,200) on all six scales tested. At P13 (5 v 5) the effect at adult-up sites is at most about 8–13% of the adult effect on the library-size scale. P12 (2 v 2) cannot be tested alone; the two young batches together show a small held-out enrichment at adult-up windows (+0.14 to +0.21, against about +1.5 to +2.3 in held-out adult batches; stratified permutation p ≈ 0.02, one-sided). This is a bound, not an absence.

### B. Sign or size depends on the scale or comparator

4. **RING1B gains at H2AK119ub-gained sites once each library's signal fraction is accounted for** (by signal-fraction scaling or by peak-centred counts), but not on raw shares. After signal-fraction scaling: +0.42 on the three 260810 pairs (+0.40 on all four; the nine 260810 mutant–control pairings give +0.31 to +0.53, control–control −0.19 to +0.10). In independent deduplicated counts at the 5,190 RING1B peaks containing an H2AK119ub gain summit, centred on RING1B peaks without H2AK119ub change, all four pairs gain (+0.21 to +0.36; control–control −0.06 to 0.00). On raw shares it is not robust (260810 mean +0.11, one pair −0.22; 260430 pair −0.08).
5. **The lab's percentile scale moves every mutant library by one factor per mark.** Within each normalization run, every plotted track has the same 99th percentile of 50 bp bins. 220 of the 238 plotted tracks lie on the rule's 0.01 output grid; the rest are the 12 ATAC tracks, 2 P12 H3K4me3 references and 4 averaged proxies.
   - Offsets relative to read depth (paired by collection date or sequencing run, except H2A.Z, H3K36me3, MeCP2-GST and P12 H2AK119ub, which are pooled over libraries; paired, H2A.Z is −0.27, MeCP2-GST −0.32 (−0.11 without the single 260404 pair) and P12 H2AK119ub −0.18):

     | Mark | Offset (dates) |
     |---|---|
     | H2AK119ub | −0.276 (−0.299, −0.435, −0.172, −0.200) |
     | H3K27ac | +0.152 (−0.046, +0.341, +0.161) |
     | H3K27me3 | +0.236 (+0.159, +0.379, +0.172) |
     | H2A.Z | −0.22 |
     | H2A.Zub | −0.29 |
     | H3K36me3 | −0.19 |
     | MeCP2-GST | −0.21 |
     | P12 H2AK119ub | −0.17 |
     | P12 H3K27me3 | +0.30 |

   - The ATAC tracks are not percentile-scaled.
   - For H2AK119ub, H3K27ac, H3K27me3 and MeCP2-GST the offset runs opposite to the change at the mark's strongest peaks. For P12 H2AK119ub and H3K27me3 the class-share changes (gained peaks up, domains down) point the same way but were not tested against the percentile; H2A.Z, H2A.Zub and H3K36me3 were not checked. DiffBind calls on BAMs use library-size factors and are unaffected.
   - Evidence: [ub_composition](investigations/ub_composition/README.md) · [offsets for all marks](reviews/opus_audit/offset_marks/README.md).
6. **On the depth scale, chromatin without gains loses share on average, because the gains take a larger share of a fixed total.**
   - Domains fall −0.165 and unmarked chromatin −0.164.
   - The lab scale makes these losses two to three times larger.
   - Across nine retrospective normalizations (22 variants), the adult H2AK119ub scale spans −0.28 (lab) to +0.38 for methods that do not rely on background bounds, and to +0.65 with them. Within that range, domains, quiet chromatin, flanks, gene bodies and other control H2AK119ub peaks change sign. Hox and DiffBind-down peaks lose on all 13 scales that do not rely on background bounds. Under the IgG-shape and uniform bounds at the 1–5% quantiles, DiffBind-down reaches +0.05 to +0.14 (16 of 22 variants lose) and Hox −0.06 to +0.03 (21 of 22 lose).
   - Gene bodies: median −0.23 (70% of genes negative) on the depth scale and −0.48 (87%) on the lab scale. Over all gene territory −0.04 versus −0.31.
7. **Whether Polycomb domains lose H2AK119ub specifically depends on the comparator.**

   | Comparator | Domains minus comparator |
   |---|---:|
   | All unmarked chromatin | −0.001 (−0.028 without Ctrl3) |
   | Intergenic unmarked chromatin | −0.04 |
   | Unmarked gene bodies | +0.05 |
   | Same compartment and distance, A | −0.15 |
   | Same compartment and distance, B | +0.21 (+0.11 to +0.21 across quintile and PC1-sign conventions) |
   | Unmarked chromatin of equal control density | −0.28 to −0.41 |
   | Local ±250 kb surround | +0.08 to +0.16 |

   - Treating unmarked reads as pure background gives the same domain signal per background read in both genotypes (−0.004). Any other background model adds an unknown ratio of background fractions, which is the per-nucleus scale in another form. Expressed as the domains' share of the signal pool, background models give −0.57 to about +1.7.
   - Cerebellar IgG background is close to territory-shaped (0.94–1.48× in every class after masking artifact pileups).
   - The ESC Bap1-KO value is −0.44, using the comparator on which the cerebellum gives −0.001. At library level the cerebellum excludes a depletion larger than about a quarter (27%) of that contrast.
8. **H3K27me3 share falls in its own domains** from about 34% to 29% of reads.
   - log2 −0.25 at date level (3/3 dates negative; interval −0.37 to −0.13) and −0.24 at library level (interval −0.51 to +0.03).
   - Against unmarked chromatin −0.29; −0.20 after signal-fraction scaling.
   - Without the Cre-positive control's pair, domain minus unmarked is −0.24.
   - A share fall of this size does not show a per-nucleus loss. In Conway et al.'s ESC libraries the domain share fell −0.58 and −0.35 while the spike-calibrated level (fly reads with input correction) changed −0.12 and +0.23. The fly-only variant gives −0.43 and −0.08.
   - The depth scale (−0.25) and the lab scale (−0.04) disagree.
9. **The H3K27me3 gain at active sites is associated with H2AK119ub gain and with H3K27ac loss, in comparable measure.**
   - Raw, active sites gaining H2AK119ub gain more H3K27me3 share than active sites without a call: +1.14 vs +0.48, 4/4 pairs. Per pair +1.08/+0.31, +1.33/+0.94, +1.14/+0.25, +0.99/+0.40. The 2025-04-01 pairs are reported at date level: +1.06 vs +0.33.
   - After balancing held-out acetylation level and change, H2AK119ub level and width, the excess is about +0.4 (+0.13 to +0.45 by method; 4/4 pairs positive).
   - At equal H2AK119ub change, H3K27ac loss predicts H3K27me3 gain by +0.47 to +0.56.
   - H2AK119ub-gained bins with 7–12-fold less acetylation still gain +0.7 to +1.0 more H3K27me3 share than bins without a call (4/4 pairs).
   - No ordering or mechanism is shown ([me3_matching](reviews/opus_audit/me3_matching/README.md)).
10. **Unmarked chromatin has a reproducible, H2AK119ub-specific megabase pattern.**
    - The share rises within about 20 kb of active elements and falls with distance, to −0.28 beyond 500 kb.
    - 1 Mb maps agree between single dates (r 0.91–0.96), also from intergenic unmarked DNA alone (0.92–0.96).
    - Losses are strongest in B-compartment and chemosensory clusters, and the strongest lie in poorly mappable DNA.
    - What explains the map:
      - control density explains 25–37%;
      - density plus other-mark proxies 49–59%;
      - a change in background fraction at most 28–44%.
    - What doesn't: the IgG megabase shape is flat after blacklist masking (SD 0.11) and uncorrelated with the map (r −0.03; −0.01 unmasked). The Math1-Cre-linked chr8 haplotype also does not explain it (ρ −0.03).
    - The map does not predict RNA changes independently of each gene's own changes. For genes without their own gained peak the slope is −0.05 (SE 0.05).

### C. Withdrawn or unsupported

- "Consistent with H2AK119ub-dependent PRC2 recruitment" as an H2AK119ub-specific reading (see 9).
- RING1B loss at Hox and domains as a Bap1 effect.
  - Raw values (Hox −0.66, domains −0.42) track each pair's signal fraction (R_quiet 1.04, 0.91, 0.59, 0.70; r 0.86 with raw Hox): raw Hox is −0.07, −0.69, −1.29 and −0.58 by pair, and the compartment-matched domain contrast +0.23, −0.38, −1.16 and −0.39. The largest losses are in mut3 and the 260430 pair; the p2 Hox loss also reflects ctrl2's high Hox enrichment (60.8 against about 40 in the other 260810 controls).
  - Scaled Hox is −0.43 on the 260810 pairs, but averaged over the three controls per mutant −0.27 and −0.35 (−0.30 and −0.37 against pooled controls), similar in size to the leave-one-out control scatter (−0.25, +0.33, −0.12, each against the other two controls pooled) and −0.65 for mut3. A null of three pairings cannot judge it, so a RING1B loss at Hox is not established.
  - Scaled ub-down (−0.24) is borderline.
- At Hox, H2AK119ub share still falls on every date (−0.63; P12 −0.44). Against their own ±250 kb surroundings HoxA (4/4 dates) and HoxB (3/4) still fall. H3K27me3 share is unchanged (−0.07) and Hox genes stay silent. The "Hox uncoupling" therefore rests on H2AK119ub alone.
- P12 H3K27me3 "weak-IP pattern; every bound class falls". Active sites and other ub peaks rise in all pairs.
- Ctrl3 heterozygous; RING1B mutants not deleted (both withdrawn the same day).
- Earlier withdrawals are listed in the register:
  - "ESC prediction failed";
  - "non-gaining genome moves as a block";
  - "percentile scale least compatible with E. coli";
  - "not the diffuse ESC spread";
  - "lab scale hides the H3K27me3 domain loss";
  - "matched in quiet chromatin";
  - the immunoblot clause;
  - "signal vs background decides" / "an IgG control would settle it";
  - the map–RNA regional association;
  - the IgG "early Bap1 experiment" assumption.

### D. Still unknown

**The amount of H2AK119ub and H3K27me3 per nucleus.**
- E. coli carry-over cannot calibrate it: H2AK119ub +0.23 (95% CI −0.08 to +0.53); H3K27me1 −0.29/−0.30; same-date duplicate SD 0.38.
- The single unquantified immunoblot cannot decide it.
- No retrospective normalization recovers a known calibrated change (section 7 below).

**Whether PRC2 follows H2AK119ub gain at active sites, beyond acetylation loss.** H3K27me3 cannot separate the two (A3). The only PRC2 occupancy panel (260522) fails IP-quality checks (A22, added after the handoff).

## Main figure

![H2AK119ub composition](investigations/ub_composition/figures/ub_composition_main.png)

[PDF](investigations/ub_composition/figures/ub_composition_main.pdf) · [Code](investigations/ub_composition/code/figure_main.py) · [Panel D data](investigations/ub_composition/results/figure_panelD.tsv).

| Panel | Shows |
|---|---|
| A | Class effects on the depth scale and on the lab's scale. Dots are the four collection dates. |
| B | Share change by distance to the nearest control H3K27ac peak, for bins outside control H3K27me3 peaks and DiffBind H2AK119ub peaks. Every stratum still contains flank, other ub-peak, active and DiffBind-invariant bins (35–42% of control fragments in the 5–100 kb strata). It is therefore not "unmarked chromatin"; the unmarked-only values are +0.36 (5–10 kb) and −0.28 (>500 kb). |
| C | Domains minus each comparator, read from the underlying tables. The equal-density comparator is now −0.28 to −0.41. |
| D | Activity scaling at control H3K27ac elements. The level comes from one H3K27ac collection date and the H3K27ac change from the others. The H2AK119ub change uses all four ub dates; in one of three splits it shares animals with the level date (like-for-like hold-out +0.07 → +0.44). |

### Polycomb classes across assays

![Polycomb classes](investigations/ub_composition/figures/polycomb_classes.png)

[PDF](investigations/ub_composition/figures/polycomb_classes.pdf) · [Code](investigations/ub_composition/code/figure_polycomb.py) · [Data](investigations/ub_composition/results/figure_polycomb_data.tsv).
- **A–E.** Class shares by assay; dots are same-date pairs.
  - The RING1B panel shows raw shares of the three 260810 pairs (filled, bar at their mean); the 260430 pair Cole asked to ignore is drawn as open markers outside the mean.
  - Its raw losses reflect a signal-fraction difference between pairs and should not be read as Bap1 effects (see C above).
- **F.** Adult H3K27me3 domain share falls with region sets not called from the compared libraries. These are domain-minus-quiet contrasts with active and bivalent bins removed: −0.32 with adult control peaks, −0.32 with the 2022 peaks, −0.34 with P12 control peaks and −0.17 with mutant-defined peaks.
- **P12 H3K27me3.** Domains fall at both dates. Quiet chromatin rises on 2024-12-06 (+0.42, +0.34) but not on 2023-08-15 (+0.03, −0.01), and active sites and other H2AK119ub peaks rise in all four pairs, so the "weak-IP" reading fits one date at most. After signal-fraction scaling, Hox H3K27me3 is lower at P12 (−0.27, 4/4 pairs), while adult Hox H3K27me3 is unchanged (−0.02). The cohorts differ, so recovery with age cannot be inferred.

## What the closing audit found in the lab's and Astra's analyses

Full list with verification status: [SUMMARY.md](reviews/opus_audit/SUMMARY.md). The items most likely to matter for the manuscripts:

| Where | Finding |
|---|---|
| BAP1 paper, Figures 1J/1M | The Parmar 2025 method sums percentile-normalized tracks, so it would inherit the −0.25 offset (inferred: the 1J/1M notebook is not on disk). On equal track totals, down calls and effect sizes halve. Down outnumbers up only while the mutant total is below about 1.07–1.15× the equal-total scale. That break-even lies inside the range of unvalidated scales, so these data cannot identify the sign. If the total per nucleus is unchanged, as the blot is taken to show, the direction holds at about half the size. |
| BAP1 paper, Figure 1L | In ChromHMM state 3 segments (±5 kb), the region set the panel uses, the H2AK119ub decrease holds only on the percentile scale (lab −0.22; depth +0.02; 0/4 dates fall). The peak-defined bivalent class used here (control H3K27me3 + H3K4me3 bins) falls on both scales (depth −0.15, lab −0.43), so the statement depends on the region set as well as the scale. |
| BAP1 paper, Figure 4H/S7D | H3K27ac share rises nearly as much in quiet chromatin as in H3K27me3 peaks (+0.19 vs +0.28). "Euchromatinized" overstates a specific excess of about +0.1 log2 share (+0.08 to +0.15 by reference), carried mainly by one collection date; against local-flank or remote references 73–98 peaks remain called up (374–380 with a date term). 4C stands. |
| BAP1 paper, text | "12%" (line 118) and "slightly more H3K27me3 down" (line 144) come from different DiffBind versions. "More perturbed over time" is not supported by call counts. Line 60's "12% of heterochromatic loci" uses the all-region denominator under full peaks. PCA panels show genotype as the main axis of variance by construction (significant sites only); on all sites genotype still separates samples, on PC2 where collection date or run is PC1 (S7C, P12 H2AK119ub). |
| BAP1 paper, RING1B (S2) | The 3v3 RING1B loss excess appears only under library-size factors with duplicates kept (789/1,061); it flips under RLE (1,923/1,112) and after deduplication (542/435). The only S2-type heatmap matrices found use the 260430 pair. |
| BAP1 paper, ATAC (S6) | The text and the figures come from two DiffBind runs ("6% down" is 5.5%). The 2:1 gain:loss ratio depends on normalization. ATAC_mut1 is a diluted mutant library. |
| BAP1 paper, annotation | S6D ATAC gains are under-represented at promoters relative to unchanged peaks; 1D holds only relatively; 3C is overstated. The promoter window is ±1 kb, which the Methods do not state. |
| BAP1 paper, Methods | The normalization text (local maxima, 271 regions, small corrections) does not describe the code (all non-zero bins, a 158-interval mask, a genotype-systematic factor). ChromHMM provenance is undocumented. |
| Methylation paper | MeCP2-GST gene-body drop: about two-thirds is scale plus pooling. "No change in young" is a bound. The two adult tables are one experiment, and age is aliased with run. The PCA "sex difference" is chrX. Result 5 magnitudes are selection-conditional. MeCP2-GST Down peaks are enriched, not specific, at Polycomb. |
| Hi-C paper | 100 kb FitHiC2 trans calls (Fig 7, S9D–F) ran without effective bias correction; they are raw-count binomial tests. The Fig 7H adult RING1B⁺ trans loss is real but smaller than published (pooled edge selection: median −0.34 to −0.40 vs −0.66). The Methods name the wrong aligner (Bowtie2 via nf-core/hic, not bwa-mem). P13 trans fraction is higher in every library. |
| Samples | DNA methylation, Hi-C and RNA libraries all match their labels (68/68; 50 rechecked by the verifier). Chromatin: 1/248 disagrees (ATAC_mut1). Early H2A.Zac mut3 and H2A.Zub mut2 are swapped. The 2024-07-25 Cre-positive control is the same animal in H2AK119ub and RNA (matched by SNPs) and probably also gave the H3K27me3 and H2A.Z 'ctrl-1' libraries (shared label and Cre carriage; not tested with SNPs). Segregating non-B6 blocks are present in every animal; only chr8 tracks genotype (associated windows chr8:33–71 Mb; the tightly Math1-Cre-linked core, about 47.5–69 Mb, lies outside the lab's Cre exclusion list except for the 175 kb insertion site). It does not explain the megabase map, Hox or chemosensory results; an RNA enrichment in the core is not detected but not excluded (OR 1.62, 95% CI 0.77–3.08). |
| Astra | Headline numbers reproduce in every study checked. Interpretation notes: the timing interaction's sign reversal follows from a compression of the late–early difference, whose constancy across ages is not identified; the developmental Hi-C magnitude is confounded with sex, batch and trans fraction. |

## What is new relative to the literature

The closest prior work is the lab's own manuscript. A delegated scan consulted 42 sources and opened 40, 10 of them as grepped full text ([literature/opus_novelty.md](literature/opus_novelty.md)). The normalization review opened 54 further sources ([norm_literature](reviews/opus_audit/norm_literature/review.md)).

| Finding | Status |
|---|---|
| Normalization | The principle is established: a relative normalization treats its reference set as unchanged (Lovén et al. 2012; Egan et al. 2016; Reske et al. 2020). New here: the demonstration on these data and on the lab's 99th-percentile rule. The panel-level consequences above. An ESC benchmark showing that the rule, and eight other retrospective methods, miss a calibrated global rise. |
| Gain scaled to activity | The categorical gain at active sites is in the manuscript and in cell-line and ESC studies (Wang 2018; Campagne 2019; Kolovos 2020). No source reported a gain graded by H3K27ac level over kilobases. Calibrated ESC evidence is split (Fursova 2021 vs Conway 2021 reanalysed here). |
| H3K27me3 and Hox | H3K27me3 moving from Polycomb-high to low-level sites after BAP1 loss is shown in ESCs (Conway 2021). The H3K27me3–acetylation association found here is consistent with the known antagonism of H3K27ac and H3K27me3. The Hox observation is now limited to H2AK119ub share loss with unchanged H3K27me3 share and silent Hox genes. RING1B loss at Hox is not established. |

## The manuscript's defence of its scale, answered with the measurements here

The Methods (`repos/astra-sources/research/bap1-paper.md`, line 499) give five reasons why the scaling did not produce the bidirectional changes.

| Manuscript argument | What the data here show |
|---|---|
| Scaling factors were small, "generally requiring corrections of less than 10%". | The runs were chained, so the last run's factors hide earlier ones. The cumulative mutant offset relative to depth is −0.276 log2 (17%) on average and −0.435 (26%) on 2024-01-03. ([trace](investigations/ub_composition/lab_trace/README.md)) |
| Total H2Aub was unchanged on the immunoblot. | One unquantified blot cannot resolve a 17–26% difference, and it favours no normalization. If the total is in fact unchanged, the depth scale is the closer one. On it, 1J/1M keep their direction at about half the size, and 1L does not. |
| A single genome-wide factor cannot produce concordant, locus-specific changes. | True for contrasts between loci within a library. But one factor moves the genotype difference of every class by the same amount, and on the H2AK119ub scale every class without gains turns negative. |
| DiffBind on unnormalized BAMs recovered the same directions. | DiffBind's default is the depth scale used here. On it, domains (−0.165) and unmarked chromatin (−0.164) fall alike. Held out, a bottom tail of the DiffBind consensus peaks the size of the down set measures −0.35 beyond the global quiet-chromatin shift, versus −0.57 for the same-size tail of count-matched unmarked windows; the 5% loss tail of H3K27me3-only domains (−0.67) exceeds matched unmarked windows (−0.61) by only −0.06. ([specific](investigations/ub_composition/specific/README.md)) |
| Loci that lost H2Aub also lost Ring1B (S2C); H2Aub decreases coincided with H3K27me3 decreases and H3K27ac increases (4M). | RING1B: after signal-fraction scaling, the losses at Hox (−0.43) and DiffBind-down sites (−0.24) are of the same order as the control–control scatter and rest largely on one mutant (mut3), so the Hox loss is not established and the DiffBind-down loss is borderline. The only S2-type matrices found use the 260430 pair. H3K27me3 share falls in domains under both nulls, but a per-nucleus loss is not shown. |

## Assessment of Astra's main claims

This is my judgment. Beyond the reproductions listed in the audit, it is not tested by new analysis.

- **Matched DNA split** (higher H3K4me3/RING1B group vs lower H3K27ac group).
  - The descriptive result is carefully supported, but the groups are defined by post-deletion chromatin changes that are known determinants of DNA methylation. A DNA divergence between them is expected.
  - The RING1B part of the group label is a low-depth screen. The group is H3K4me3-led, and its DNA result does not depend on RING1B.
- **Strand result.** Exploratory, and probably secondary to reduced progress of de novo methylation.
- **Correction register.** High value.

## Which claim most deserves independent review

**The normalization result and its panel-level consequences.** A reviewer can check it in an hour from the lab script and the plotted tracks. The most direct tests:
1. The break-even analysis for Figures 1J/1M ([parmar_method](reviews/opus_audit/parmar_method/README.md)).
2. The ESC benchmark, in which the lab rule recovers about 4% of a calibrated rise ([norm_compare](reviews/opus_audit/norm_compare/README.md)).

The open link is whether the submitted panels used these tracks; the 1J/1M notebook is not on EC2. The decisive experiment is a calibrated measurement of total H2AK119ub per nucleus.

## Next tests

1. **Per-nucleus amount.** Measure H2AK119ub per H2A and H3K27me3 per H3 in the same adult nuclei preparations, by targeted mass spectrometry or replicated quantitative immunoblots with a dilution series. Telling 0% from +12% needs roughly 11–12 animals per genotype if the between-animal CV is about 10% (an assumed value; ask the facility for its CV).
2. **Calibrated CUT&RUN going forward.** This is Cole's planned DNA-quantified spike-in ([design](reviews/opus_audit/norm_literature/review.md)):
   - count genomes remaining per tube with species-specific qPCR or fluorometry;
   - an IgG tube per genotype;
   - an efficiency control;
   - replicate tubes;
   - a control mark in the same tubes.
3. **Restate the manuscript panels** with library-size or TMM normalization beside the percentile scale:
   - show unmarked chromatin beside every heterochromatin panel;
   - state break-even values for absolute claims;
   - fix the text and label items in the audit summary.
4. **Check the sample records:**
   - ATAC_mut1;
   - the early H2A.Zac/H2A.Zub swap;
   - H2AZ_adult_ctrl5 (zero floxed-core reads);
   - the 260812 "Bap1 mut" H3K27ac library;
   - the genotypes of 260810 RING1B index 2 and 4.
5. **Extend the Cre exclusion list** to chr8:43–72 Mb, so that chr8:30–72 Mb is flagged for genotype contrasts (the tightly Cre-linked core is about 47.5–69 Mb; 44–46 Mb cannot be read).
6. **Repeat PRC2 CUT&RUN rather than rescue the 260522 panel.** All 16 EZH2, SUZ12, JARID2 and RING1B tracks of 260522 fail a pre-stated IP-quality gate (about 1× territory in every class; the same code recovers 23–28× bivalent enrichment in the 260810 RING1B controls; [prc2_panel](investigations/prc2_panel/README.md), A22). JARID2 and SUZ12 with an IgG per genotype would test whether PRC2 follows H2AK119ub gain beyond acetylation loss, which these data leave open.

## Advice and process

- **Fable 5.2.**
  - Before the audit it was consulted eight times: at takeover, after the first numbers, after O3, after the red team, twice during consolidation, on whether to run another test, and after the O5 IgG results.
  - During the audit it was consulted three times: at its start (plan), before this revision (framing) and before closing (final check). Two further consultations shaped the post-handoff A22 gate and checked its write-up. [Advice log](reviews/opus_fable/README.md).
  - The before-revision consultation removed an overstatement about 1J/1M. I had said data-driven scales sit beyond the break-even; those scales are themselves unsupported.
- **Agents.** Eleven delegated agents ran before the audit. During the audit, about 75 auditor and verifier agents (38 units, each checked by a verifier) ran in six workflows, followed by a final fact-check workflow. A first launch as plain agents (14) was stopped within two minutes when the Workflow tool became available. Several agents reported the advisor tool rate-limited.
- **Incidents.**
  - Two of the literature agent's web queries included the PI's surname and "UC San Diego" with general topic words; no lab data or unpublished text was sent.
  - Two subagents used broad `pkill` patterns (about 10:19 and 13:00 UTC); neither matched a running process of mine.
  - Two claims reported to Zara during the audit were withdrawn the same day. Both were recorded at 16:18: Ctrl3 'probably heterozygous' (withdrawn 19:30 after the PI's note) and RING1B 'two mutants not deleted' (reported to Zara as a conflict with the PI's note at about 19:35, withdrawn 19:58).
  - The FASTQ files in `/data/fastq` (lab, not writable by this sandbox) were removed at 20:01:35 UTC; the QC folders remain. Zara was told by Slack (21:25, corrected 23:01).
- **Model provenance.** 16 turns between 14:52 and 15:23 UTC ran on `claude-opus-4-8` (waits, a Slack read, a link check); all analysis ran on Opus 5.5.
