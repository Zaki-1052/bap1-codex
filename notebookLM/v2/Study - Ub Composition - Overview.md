# Study - Ub Composition - Overview

<!-- research/investigations/ub_composition/README.md -->
# Where does the H2AK119ub go after Bap1 loss?

Opus 5.5 investigation, December 19, 2026. Rerun guide: [REPRODUCE.md](REPRODUCE.md). Questions O1–O5 in the [hypothesis register](../../memory/hypotheses.md#opus-55-overnight-continuation-session-4632e8ff-from-1000-utc-dec-19). Predictions for O1 and O2 were recorded before their outcomes; O3 and its follow-ups were suggested by O1 results and are post hoc; O4 and O5 were checks on O1 whose predictions were recorded before computing. Every later revision is kept. Main figure: [PDF](figures/ub_composition_main.pdf) · [PNG](figures/ub_composition_main.png) · [code](code/figure_main.py).

![Main figure](figures/ub_composition_main.png)

Second figure, Polycomb classes across assays: [PDF](figures/polycomb_classes.pdf) · [PNG](figures/polycomb_classes.png) · [code](code/figure_polycomb.py). Its RING1B panel uses the three 260810 pairs Cole designated; the 260430 pair is drawn as open markers and left out of the mean.

## Closing-audit corrections (December 19, about 21:40 UTC)

The Opus closing audit (16:00–21:30 UTC) checked this study after its outcomes were known. Readable summary: [SUMMARY.md](../../reviews/opus_audit/SUMMARY.md). Evidence register: [README.md](../../reviews/opus_audit/README.md). The current report is [OPUS_REPORT.md](../../OPUS_REPORT.md); this page now matches its numbers. Changes made here:

- **H3K27me3 at active sites (summary item 3).** The excess H3K27me3 gain at active sites gaining H2AK119ub (+1.14 vs +0.48) shrinks to about +0.4 once acetylation level and loss, H2AK119ub level and width are balanced. At equal H2AK119ub change, H3K27ac loss predicts H3K27me3 gain by +0.47 to +0.56. The reading "consistent with H2AK119ub-dependent PRC2 recruitment" is withdrawn in favour of two partly separable associations ([me3_matching](../../reviews/opus_audit/me3_matching/README.md)).
- **RING1B.** Now reported on the three 260810 pairs, per [Cole's note](../../memory/pi_notes.md), with the 260430 pair as a sensitivity. Raw RING1B losses at Hox and domains follow a signal-fraction difference between pairs. After scaling, the Hox loss is not supported as a Bap1 effect. The robust result is a gain at DiffBind H2AK119ub-gained sites (+0.42; +0.40 on all four pairs) ([ring1b_propagation](../../reviews/opus_audit/ring1b_propagation/README.md), [verifier](../../reviews/opus_audit/code_delegates_2/verify/README.md)). The withdrawn audit claim that two RING1B mutants were not deleted is not used: their genotype cannot be determined from these data.
- **Numbers corrected:**
  - P12 share of the held-out adult effect: 45% (H2AK119ub) and 33.5% (H3K27ac), not 46% and 33%;
  - control developmental change, now with held-out controls: H3K27ac +1.45 vs +0.82, H2AK119ub +0.45 vs +0.12;
  - lab-scale offsets: H3K27ac +0.152 (dates −0.046, +0.341, +0.161), not +0.155; H3K27me3 +0.159 (2024-01-03), +0.379 (2024-07-25), +0.172 (2025-04-01), with two date labels corrected;
  - gene bodies on the corrected depth scale: median −0.23 (70% of genes negative), aggregate −0.04;
  - unmarked chromatin of equal control density: domains minus comparator −0.28 to −0.41, not −0.33 to −0.38;
  - adult H3K27me3 domain loss: 3/3 collection dates, not "4/4 pairs"; −0.20 after signal-fraction scaling, not −0.21;
  - background models, as the domains' share of the signal pool: −0.57 to about +1.7, not −0.57 to +0.44;
  - IgG enrichment over territory: 0.94–1.48× after masking artifact pileups;
  - unmarked chromatin beyond 500 kb from active elements: −0.28, not −0.29.
- **IgG provenance.** Cole's IgG files are byte-identical to the 2023 tracks used in O5. Both libraries are Bap1-intact and female, probably from young CDH1-colony animals. Their "ctrl"/"mut" labels carry no Bap1 contrast ([igg_new](../../reviews/opus_audit/igg_new/README.md)).
- **P12 H3K27me3.** The register sentence "…weak-IP pattern: quiet +0.20, every bound class down" (12:57 entry) was false. Active sites and other H2AK119ub peaks rise in all four pairs. Quiet chromatin rises on one of the two dates only.
- **H2AK119ubLateCtrl3** is a Cre-positive, Bap1-intact control (Cole). Without it, class effects move by at most 0.03 ([leave_ctrl3_out](../../reviews/opus_audit/leave_ctrl3_out/leave_ctrl3_out.tsv)).
- **Code fixes**, with old outputs under `superseded/`. The converter for lab-BAM fragments (P12 libraries and adult RING1B) kept only half of the proper pairs; the files were rebuilt with all pairs and every dependent step was rerun ([fix_rerun](../../reviews/opus_audit/fix_rerun/README.md)). Also fixed: float32 sums in `p99_other_marks.py`; held-out controls in `temporal.py` and `level_strata.py`.
- **Unchanged:** the lab percentile offset (H2AK119ub −0.276, reproduced blind); the activity-graded gain at active elements; about half of the adult change present at P12; the megabase map; no independent regional RNA link.

## Summary

1. **The lab's percentile normalization lowers every mutant H2AK119ub library by about 17% (log2 −0.276; dates −0.17 to −0.44).** The script equalizes the 99th percentile of 50 bp bins across libraries. In mutants that percentile is dominated by gained peaks, including new peaks in control-quiet chromatin. On the resulting scale every class without gains appears to lose. H3K27me3-only domains change −0.435, quiet chromatin −0.436 and control active sites +0.06. These lab-scale values are the depth-scale values plus one constant per library, so they add no evidence about specificity. What they show is that the scale itself produces an apparent genome-wide loss. The script also differs from the Methods text.
   - The plotted H3K27ac and H3K27me3 tracks carry date-paired offsets of +0.152 (−0.046, +0.341, +0.161) and +0.236 (+0.159, +0.379, +0.172); pooled over tracks, +0.20 and +0.22. Each runs opposite to the change at the mark's strongest peaks. Within each mark every track has an identical 99th percentile ([p99](results/p99_other_marks.tsv), [offsets](results/p99_other_marks_offsets.tsv)). The same rule produced 220 of 238 plotted CUT&RUN tracks across marks ([offset_marks](../../reviews/opus_audit/offset_marks/README.md)).
   - Gene bodies: on the depth scale the per-gene median is −0.23 (70% of genes negative) and the aggregate over all gene territory −0.04; on the lab scale −0.48 (87%) and −0.31. The percentile scale roughly doubles the typical gene-body decrease and makes it near-universal; it does not create it ([corrected depth scale](../../reviews/opus_audit/code_delegates_1/README.md)).
   - Reproduced by a delegated trace, my own recomputation from the plotted tracks (panel A), an [adversarial reimplementation](../../reviews/opus_redteam/README.md) and a [blind re-derivation](../../reviews/opus_audit/rederive_offsets_background/README.md) in the closing audit. These are implementations on the same plotted tracks, not independent biological data.
2. **On the depth (library-share) scale, H2AK119ub share moves toward active regulatory elements and their surrounding kilobases.** Control active sites gain +0.33 log2, positive on all four collection dates (+0.31 without the Cre-positive control). The gain rises with the element's control H3K27ac level, from +0.08 in the lowest decile to +0.46 in the highest (panel D; level and H3K27ac change from different collection dates; a like-for-like hold-out gives +0.07 → +0.44). H3K27ac falls from −0.12 in the lowest decile to −0.42 in decile 9 (−0.38 in the top decile). The gain is nucleosomal and peaks 1–2 kb from accessible summits, with a smaller gain at the summits themselves. That argues against non-specific cutting of open chromatin. At about 3,650 elements selected for the adult pattern, about half of the held-out adult H2AK119ub gain (45%) and a third of the H3K27ac loss (33.5%) are already present at P12. In controls these elements normally gain more H3K27ac (+1.45 vs +0.82 at elements with neither change) and more H2AK119ub (+0.45 vs +0.12) with age, measured in held-out control libraries. Two ages from different animals cannot order events within cells.
3. **Whether H3K27me3 domains lose H2AK119ub "specifically" is unresolved.** The answer depends on the comparator (panel C):
   - all unmarked chromatin (dilution null): −0.001 (−0.028 without the Cre-positive control);
   - unmarked chromatin at the same compartment score and distance from activity: −0.15 in A, +0.21 in B (+0.11 to +0.21 across quintile conventions);
   - unmarked chromatin of equal control density: −0.28 to −0.41 across density units and quiet-window filters ([reconciled range](../../reviews/opus_audit/code_delegates_1/verify/README.md#reconciled-comparator-range-for-primary));
   - the local ±250 kb surround: +0.08 to +0.16 ([specific/](specific/README.md)).

   **H3K27me3 share rises at active sites, in association with both H2AK119ub gain and H3K27ac loss.** Raw, active sites gaining H2AK119ub gain more H3K27me3 share than active sites without a call: +1.14 vs +0.48, larger in all four pairs. The two 2025-04-01 pairs share no date with any H2AK119ub library; at date level they give +1.06 vs +0.33. These sites also start more acetylated and lose more H3K27ac. After balancing held-out acetylation level and change, H2AK119ub level and width, the excess is about +0.4 (+0.13 to +0.45 by method; 4/4 pairs positive). At equal H2AK119ub change, H3K27ac loss predicts H3K27me3 gain by +0.47 to +0.56. H2AK119ub-gained bins with 7–12-fold less acetylation still gain +0.7 to +1.0. These are two partly separable associations; the data cannot order them or show recruitment ([me3_matching](../../reviews/opus_audit/me3_matching/README.md)).

   H3K27me3 share in its own domains falls from about 34% to 29% of reads (log2 −0.24 on 3/3 dates; library-level interval −0.51 to +0.03). Against unmarked chromatin it is −0.29, and −0.20 after signal-fraction scaling; without the Cre-positive control's pair, domains minus unmarked chromatin is −0.24. The fall holds with region sets not called from these libraries. As domains minus unmarked chromatin by date, adult control peaks give −0.32, the 2022 peaks −0.32, P12 control peaks −0.34 and mutant-defined peaks −0.17. A share fall of this size does not show a per-nucleus loss of the same size. In Conway et al.'s ESC libraries the domain share fell −0.58 and −0.35, while the spike-calibrated domain level changed −0.12 and +0.23 with Astra's input-corrected factor (−0.43 and −0.08 with fly reads alone). At Hox, H3K27me3 share is unchanged (−0.07) while H2AK119ub share falls (−0.63 adult; −0.44 at P12) ([other_assays/](other_assays/README.md)). RING1B raw share also falls at Hox, but that loss is not supported as a Bap1 effect (see [Interpretation and limits](#interpretation-and-limits)).

   Under the dilution null, replicated loss beyond the scatter of count-matched quiet windows covers about 1% of domain fragments. Background models do not settle it. The two cerebellar IgG tracks (2023; the same files Cole supplied) are close to territory-shaped: 0.94–1.48× in every class after masking artifact pileups (O5 reported 0.95–1.37× without masking). Both IgG libraries are Bap1-intact, so their labels carry no genotype contrast ([igg_new](../../reviews/opus_audit/igg_new/README.md)). Treating unmarked H2AK119ub reads as pure background leaves domain signal per background read unchanged (−0.004 log2). Any other background model adds an unknown ratio of background fractions between genotypes, equivalent to the per-nucleus scale. Expressed as the domains' share of the signal pool, background models give −0.57 to about +1.7, depending on the fractions assumed (+0.44 at a background fraction of 0.5, +1.46 at 0.6) ([O5](../../memory/hypotheses.md), [check](logs/background_reference.log)). All four Hox clusters lose H2AK119ub share on every date.
4. **Quiet chromatin carries a reproducible, H2AK119ub-specific megabase pattern.**
   - The share rises within about 20 kb of active elements and falls with distance from them, to −0.28 beyond 500 kb in unmarked chromatin (sensitivity tables; panel B plots a broader bin set, +0.32 to −0.24). Without the outcome-derived DiffBind restriction the gradient runs +0.40 to −0.26.
   - 1 Mb maps agree between single collection dates at r = 0.91–0.96.
   - Losses fall on chemosensory and secretory gene clusters (Olfr, Vmn, Mup, Skint, Esp, Scgb). Gains fall in gene-poor regions holding long neuronal genes (Cadm2, Kcnip4, Pcdh9, Epha5).
   - Control density explains a quarter to a third of the map; the residuals still agree between disjoint date pairs (r 0.89–0.97). GC content and readable fraction explain 13%. A map built from intergenic quiet DNA alone agrees between dates at r 0.92–0.96, and H3K27me1 (other animals) moves the opposite way (r −0.60).
   - Not a background or strain effect. The IgG megabase shape is flat and uncorrelated with the map (r −0.03), and a change in background fraction explains at most 28–44% of its variance ([igg_new](../../reviews/opus_audit/igg_new/README.md)). The Math1-Cre-linked chr8 haplotype does not explain it either (ρ −0.03; [snp_blocks](../../reviews/opus_audit/snp_blocks/README.md)).
   - No independent regional link to RNA. The whole-quiet map predicts adult RNA decreases (−0.26, SE 0.04). For genes without their own gained H2AK119ub peak, however, the intergenic-only map gives −0.05 (SE 0.05). What remains is the gene-body association the lab already described ([log](logs/map_intergenic_rna_own.log)).
   - In the B compartment, megabases whose compartment score moves toward A in mutants keep H2AK119ub share (ρ ≈ 0.5).
5. **The absolute scale is unresolved.** Library shares cannot distinguish two cases. In one, total H2AK119ub rises about 12% and non-gaining chromatin stays unchanged. In the other, the total is constant and non-gaining chromatin loses about 11%. E. coli carry-over reads are abundant and evenly spread, but they come from one reagent pool whose dose varies about 170-fold between collection dates. Their tube-to-tube spread (0.38 log2) is too large. Mutant minus control is +0.23 (95% CI −0.08 to +0.53) for H2AK119ub and −0.29/−0.30 for H3K27me1, the control mark collected on other dates. Input per reaction may differ between genotypes. [spike/](spike/README.md). Nine retrospective normalizations put the adult H2AK119ub scale anywhere from −0.28 to +0.38, or to +0.65 with background bounds that the audit found unsupported, and none recovers a known calibrated change ([norm_compare](../../reviews/opus_audit/norm_compare/README.md)).

## Why ask

The Bap1 manuscript describes bidirectional *redistribution* of H2AK119ub at constant total: gains at active euchromatic sites, losses at H3K27me3 heterochromatin and in gene bodies. A limiting PRC1 pool is proposed for the losses. Every analysis behind this uses a relative scale: DiffBind with default library-size normalization, or the percentile scale. A relative scale forces any gain to appear as a loss elsewhere. In mouse ESCs, spike-in calibration shows that Bap1 loss raises H2AK119ub 1.5–3-fold throughout the genome and that Polycomb domains rise least (Fursova et al. 2021, [Genes Dev 35:749](https://doi.org/10.1101/gad.347005.120); Conway et al. 2021, [Mol Cell 81:3526](https://doi.org/10.1016/j.molcel.2021.06.020)).

## Method

Each library's unique, MAPQ≥30, autosomal fragments are assigned by midpoint to one of seven classes defined **only from control data**. The data are adult consensus control peaks from the lab's `Func_annotation_v2/subtracted_bedfiles/consensus/Epi` folder.

| Class | Definition | Share of readable territory |
|---|---|---:|
| me3_only | control H3K27me3 peak, no control H3K27ac/H3K4me3/ATAC peak | 3.1% |
| bivalent | control H3K27me3 overlapping an active control peak | 0.1% |
| active | control H3K27ac, H3K4me3 or ATAC peak, no H3K27me3 | 4.5% |
| ub_other | control H2AK119ub peak outside the above | 3.7% |
| flank | within 5 kb of any of the above | 18.7% |
| quiet_genic | inside a GENCODE vM25 gene span | 30.4% |
| quiet_inter | everything else readable | 39.5% |

"Readable" excludes assembly gaps and 50 bp bins that are mostly N in the laboratory's hard-masked mm10, which covers 45% of the autosomes. The genotype effect is the mean over collection dates of log2(mutant share / control share). The four adult H2AK119ub collection dates pair one or two controls with one or two mutants (sexes and ages differ between dates). The 2024-07-25 date includes H2AK119ubLateCtrl3, a Cre-positive, Bap1-intact control. Collection dates are the experimental units. A contrast between two classes is independent of any library-wide scale.

The Math1-Cre artifact regions (7.45 Mb, mostly the chr8:30–43 Mb block) were not excluded and are labelled quiet. Excluding them would move O1 class effects by at most 0.004 and the O3 quiet stratum beyond 500 kb from −0.243 to −0.264 ([upstream](../../reviews/opus_audit/upstream/README.md)). This is recorded as a limitation; the analyses were not rerun.

[Class construction](code/composition.py) · [Summary](code/summarize.py) · [DiffBind cross-tabulation](code/crosstab.py) · [Compartment and distance](code/compartment_axis.py) · [Matched contrasts](code/compartment_matched.py) · [Lab-scale check](code/verify_lab_scale.py) · [Megabase checks](code/map_density_residual.py), [PC1](code/map_pc1.py), [GC](code/map_gc.py)

## Evidence

### Class shares (adult H2AK119ub, 12 libraries)

| Class | Depth scale, mean of 4 dates (range) | Lab scale (plotted tracks) |
|---|---:|---:|
| control active sites | +0.330 (+0.153 to +0.515) | +0.060 |
| other control ub peaks | +0.199 (+0.150 to +0.251) | −0.080 |
| within 5 kb of peaks | +0.161 (+0.130 to +0.208) | −0.112 |
| quiet intergenic | −0.126 (−0.183 to −0.089) | −0.404 |
| quiet genic | −0.210 (−0.231 to −0.189) | −0.479 |
| control H3K27me3-only domains | −0.165 (−0.245 to −0.102) | −0.435 |
| all readable | 0 by definition | −0.276 (−0.435 to −0.172) |

Sources: [date effects](results/date_effects.tsv) · [library shares](results/library_shares.tsv) · [lab scale](results/lab_scale_effects.tsv) · [logs](logs/).

### Checks performed

| Check | Result | Where |
|---|---|---|
| Blind reimplementation with interval arithmetic | every date effect within 0.003 | [verify/](verify/README.md) |
| Duplicates, MAPQ 1/42, fragment length, full unmasked mm10 (three pairs) | domains minus quiet stays within ±0.04 | [sensitivity/](sensitivity/README.md) |
| Positive control: Conway Bap1-KO ESCs, same share method | domains minus quiet −0.43, −0.45; fly spike-in shows every class rising, domains least. The cerebellar interval excludes a depletion larger than about a quarter of the ESC contrast at library level (one-eighth on the four-date interval) | [esc_control/](esc_control/README.md) |
| Lab normalization trace | script, factors, 99th-percentile composition, DiffBind defaults, reimplemented 1J/1M; Methods mismatch. Its "depth" region scale was coverage per fragment; corrected in the audit | [lab_trace/](lab_trace/README.md), [correction](../../reviews/opus_audit/code_delegates_1/README.md) |
| Held-out sizing of specific losses with count-matched quiet null | ~1% of domain fragments; Hox lose on every date | [specific/](specific/README.md) |
| Accessibility artifact | gain is mononucleosomal and peaks 1–2 kb from summits; subnucleosomal summit fragments −0.09 | [profiles](../temporal_order/results/summit_zone_effects.tsv) |
| Other marks as specificity controls | megabase pattern not shared by H3K27ac (r −0.15); H3K27me1 (other animals) moves the opposite way (r −0.50; −0.60 on the intergenic map); H3K4me3 not reproducible | [specific/](specific/README.md) |
| Enrichment-strength alternative for the megabase map | residuals after a density fit replicate at r 0.89–0.97 | [log](logs/map_density_residual.log) |
| Closing-audit blind re-derivation | offsets, background result, Hox values, H3K27me3 groups and compartment contrasts within 0.02 | [rederive_offsets_background](../../reviews/opus_audit/rederive_offsets_background/README.md), [rederive_me3_compartment](../../reviews/opus_audit/rederive_me3_compartment/README.md) |
| Without the Cre-positive control (Ctrl3) | class effects move ≤0.03 | [leave_ctrl3_out](../../reviews/opus_audit/leave_ctrl3_out/leave_ctrl3_out.tsv) |
| Full-pair rebuild of the lab-BAM fragment files | no quoted number changes sign; changes ≤0.03 except where a held-out estimator replaced a non-held-out one | [fix_rerun](../../reviews/opus_audit/fix_rerun/README.md) |
| Strain background | segregating non-B6 blocks in every animal; only chr8:49–69 Mb tracks genotype, and it drives no result here | [snp_blocks](../../reviews/opus_audit/snp_blocks/README.md) |

### What changed in my own reading during the day

* At 10:08 I wrote that the ESC-like pervasive prediction "failed" and that the non-gaining genome "moves as a block". Both statements were wrong and are withdrawn in the register. Shares cannot test a pervasive rise: in the ESC control the quiet share stays flat while the calibrated signal triples. Quiet chromatin is not a block; it follows distance from activity, compartment and density.
* The pooled domain-minus-quiet null (−0.001) averages opposite contrasts in A and B. I sent this pooled statement to Zara at 10:53, before the stratified results, and corrected it in the same thread at 12:51 UTC.
* The closing audit changed three readings: the H3K27me3 gain at active sites is not specific to H2AK119ub gain; the RING1B losses are not supported as Bap1 effects; and the P12 H3K27me3 "weak-IP" sentence was false. See [Closing-audit corrections](#closing-audit-corrections-december-19-about-2140-utc).

## Interpretation and limits

* **Observation (strongly supported, relative scale).** Bap1 loss shifts H2AK119ub within the library toward active elements and their kilobase neighbourhoods, in proportion to element activity. H3K27me3 share rises at active sites in association with both H2AK119ub gain and H3K27ac loss; its fall in domains is a share change whose per-nucleus meaning is unknown. Quiet chromatin far from activity, and especially B-compartment and chemosensory-cluster chromatin, loses share.
* **Methodological finding (reproduced by four implementations on the same plotted tracks).** The lab's percentile scale places a −0.28 offset on every mutant library, so on that scale every class without gains appears to lose H2AK119ub. A single unquantified immunoblot cannot decide between scales. The E. coli carry-over estimate (+0.23, 95% CI −0.08 to +0.53) is too noisy to decide the absolute change, and the H3K27me1 control (−0.29, −0.30) suggests unequal input between genotypes. No scale is privileged by these data.
* **Not established.** It is not established that Polycomb domains lose H2AK119ub per nucleus, that PRC1 is titrated away from them, or the direction of total change.
  - RING1B is reported on the three 260810 pairs Cole designated, with the 260430 pair as a sensitivity. Raw RING1B shares fall at Hox (−0.68 on the 260810 pairs; per pair −0.07, −0.69, −1.29; −0.58 for 260430) and in domains relative to compartment-matched quiet chromatin (−0.42, 2/3 pairs negative). These raw changes follow the library signal fraction (R_quiet 1.04, 0.91, 0.59; 0.70 for 260430). They are carried mainly by the mutant with the lowest signal fraction (mut3) and, at Hox in the second pair, by an outlying control.
  - After signal-fraction scaling, RING1B at Hox is −0.43 on the 260810 pairs (−0.34 on all four). Averaged over the three controls, mut1 and mut2 (−0.27, −0.35) are of similar size to the leave-one-out control scatter (−0.25, +0.33, −0.12); mut3 (−0.65) is clearly larger. A control null of three pairings cannot judge this. The Hox and domain RING1B losses are therefore not supported as Bap1 effects. DiffBind-down sites (−0.24 scaled) are borderline.
  - The robust RING1B result is a gain at DiffBind H2AK119ub-gained sites: +0.42 after scaling on the 260810 pairs (+0.40 on all four). It is present in all three 260810 mutants (in raw shares for mut1 and mut2, after scaling for mut3) and exceeds every control–control pairing (absolute values 0.09–0.19). It agrees with the manuscript's Figure S2E ([ring1b_propagation](../../reviews/opus_audit/ring1b_propagation/README.md), [verifier](../../reviews/opus_audit/code_delegates_2/verify/README.md)).
  - The RING1B genotypes of 260810 mut1 and mut2 cannot be determined from floxed-core coverage once PCR duplicates are collapsed; the lab record stands.
  - P12 H3K27me3 domains fall relative to compartment-matched quiet chromatin (−0.53, 2/2 dates). Raw P12 H3K27me3 shares do not show a uniform weak-IP pattern: quiet chromatin rises on 2024-12-06 only, and active sites and other H2AK119ub peaks rise in all four pairs.
* **Mappability caveat for the megabase map.** The 20 strongest loss megabases lie in the least-mappable 16% of the genome, and one same-date H3K27ac pair shares the loss tail. Treat the chemosensory-cluster losses as mappability-sensitive; the gains and the overall map survive the [red-team checks](../../reviews/opus_redteam/README.md).
* **Mechanistic hypothesis (untested).** Kilobase-scale accumulation that scales with activity fits ubiquitination by non-canonical PRC1 sampling active chromatin, normally erased by BAP1. Such complexes include the PCGF3/5–AUTS2 complexes described in neurons (Gao et al. 2014, [Nature 516:349](https://doi.org/10.1038/nature13921)). If total ubiquitin conjugate or PRC1 capacity were limiting, remote chromatin would lose. Neither step is measured here.

## Further tests that could decide it

1. Spike-in calibrated CUT&RUN (or CUT&RUN with a fixed nucleosome spike such as SNAP-CUTANA, if an H2AK119ub panel exists) on matched control and mutant nuclei counts, with replicate tubes per animal. This would decide the absolute scale. Cole's planned DNA-quantified spike-in is one design ([norm_literature](../../reviews/opus_audit/norm_literature/review.md)).
2. Quantitative immunoblot or mass spectrometry of H2AK119ub/H2A with replicates able to detect a 10–15% change.
3. An IgG or no-antibody CUT&RUN processed beside each genotype's libraries, to measure the shape of the background. Its amount per nucleus still needs a yield reference, such as a spike-in or the per-nucleus ratio in test 2.
4. H3K9me3 profiles, or lamina association, at the chemosensory clusters that lose H2AK119ub share.

## Superseded statements in delegated reports

The agents' README files are kept as written. These statements in them were later revised. The [hypothesis register](../../memory/hypotheses.md) records each revision and its reason; the closing-audit evidence is in the [audit register](../../reviews/opus_audit/README.md).

| Folder | Statement | Current reading |
|---|---|---|
| [other_assays/](other_assays/README.md) | Adult H3K27me3: "the diffuse spread into quiet chromatin that a pervasive, ESC-like redistribution would predict is not seen" | Withdrawn. The domain-minus-quiet contrast resembles the ESC value (−0.52, −0.25), and a flat quiet share cannot exclude a per-nucleus rise. |
| [other_assays/](other_assays/README.md) | RING1B bottom line: a loss "at the domain loci that lose H2AK119ub and at Hox" beyond a uniform signal-to-noise change, in 4/4 pairs | Restated on the three 260810 pairs. Raw losses follow signal fraction; scaled Hox is not supported as a Bap1 effect; DiffBind-down is borderline; the gain at H2AK119ub-gained sites is robust (+0.42). A dated note now heads that README. |
| [other_assays/](other_assays/README.md) | Adult H3K27me3 domain share "falls in 4/4 pairs"; H3K27me3 rises "where H2AK119ub rises" | 3/3 collection dates; library-level interval −0.51 to +0.03. The rise is associated with both H2AK119ub gain and H3K27ac loss ([me3_matching](../../reviews/opus_audit/me3_matching/README.md)). |
| Register, 12:57 entry | "Raw P12 H3K27me3 libraries show the weak-IP pattern: quiet +0.20, every bound class down" | False. Active sites and other H2AK119ub peaks rise in all four pairs; quiet chromatin rises on 2024-12-06 only. |
| [lab_trace/](lab_trace/README.md), [esc_control/](esc_control/README.md) | The pervasive (ESC-like) prediction "failed" or the "pervasive prediction failed still stands" | Withdrawn. Shares cannot test a pervasive rise. |
| [lab_trace/](lab_trace/README.md) | Region "depth scale": gene bodies median −0.20 (68% negative), aggregate −0.01; H3K27me3 regions and quiet windows −0.15 | That scale was coverage per fragment, biased by fragment length. On readable shares: −0.23 (70%), −0.04 and −0.18 ([code_delegates_1 F1](../../reviews/opus_audit/code_delegates_1/README.md)). |
| [lab_trace/](lab_trace/README.md) | H3K27me3 regions minus quiet windows of matched density −0.33 to −0.38; "the 'non-gaining genome moves as a block' summary holds for class averages" | −0.28 to −0.41 across density units and quiet filters. "Block" is withdrawn (quiet chromatin follows distance, compartment and density). `specific/` still uses "block" as its name for the global unmarked reference. |
| [lab_trace/](lab_trace/README.md) | Treat quiet chromatin with signal gains as "not established" | Control-quiet windows near new mutant peaks gain +0.59 on held-out dates; away from them, matched quiet windows are about flat ([verifier](../../reviews/opus_audit/code_delegates_1/verify/README.md)). |
| [sensitivity/](sensitivity/README.md) | Quiet intergenic share −0.29 beyond 500 kb | −0.28 (−0.2848) in the results tables; +0.40 to −0.26 without the outcome-derived DiffBind restriction. |
| [sensitivity/](sensitivity/README.md) | "Interpretation": H2AK119ub share is redistributed toward neighbourhoods of active elements and diluted far from them | Kept as an observation on the depth scale only; no absolute claim. |
| [reviews/opus_redteam/](../../reviews/opus_redteam/README.md) | The E. coli carry-over "points the other way" from the lab scale (+0.50 per date) | Superseded. The H3K27me1 control mark gave −0.29/−0.30, so equal input between genotypes fails and the carry-over cannot calibrate either scale. |
| Register, O5 (14:27) | IgG "mut vs ctrl" read as a possible Bap1 comparison | Both IgG libraries are Bap1-intact; the labels carry no Bap1 contrast ([igg_new](../../reviews/opus_audit/igg_new/README.md)). |
| early O1 notes in the register | "The non-gaining genome moves as a block" | Withdrawn; quiet chromatin follows distance, compartment and density. |
| O3 follow-up in the register | Megabase map predicts RNA independently of genes' own peaks | Withdrawn after the own-peak refit (−0.05, SE 0.05). |
