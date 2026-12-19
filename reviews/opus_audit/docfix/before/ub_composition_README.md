<!-- research/investigations/ub_composition/README.md -->
# Where does the H2AK119ub go after Bap1 loss?

Opus 5.5 investigation, December 19, 2026. Rerun guide: [REPRODUCE.md](REPRODUCE.md). Questions O1–O3 in the [hypothesis register](../../memory/hypotheses.md#opus-55-overnight-continuation-session-4632e8ff-from-1000-utc-dec-19). Predictions for O1 were recorded before outcomes. O3 and the follow-ups were suggested by O1 results. Every later revision is kept. Main figure: [PDF](figures/ub_composition_main.pdf) · [PNG](figures/ub_composition_main.png) · [code](code/figure_main.py).

![Main figure](figures/ub_composition_main.png)

Second figure, Polycomb classes across assays: [PDF](figures/polycomb_classes.pdf) · [PNG](figures/polycomb_classes.png) · [code](code/figure_polycomb.py).

## Summary

1. **The lab's percentile normalization lowers every mutant H2AK119ub library by about 17% (log2 −0.276; dates −0.17 to −0.44).** The script equalizes the 99th percentile of 50 bp bins across libraries. In mutants that percentile is dominated by gained peaks, including new peaks in control-quiet chromatin. On the resulting scale every class without gains appears to lose. H3K27me3-only domains change −0.435, quiet chromatin −0.436 and control active sites +0.06. These lab-scale values are the depth-scale values plus one constant per library, so they add no evidence about specificity. What they show is that the scale itself produces an apparent genome-wide loss. The script also differs from the Methods text. The plotted H3K27ac and H3K27me3 tracks carry date-paired offsets of +0.16 and +0.24 (pooled +0.20 and +0.22), again opposite to the change at their strongest peaks. Within each mark every track has an identical 99th percentile ([p99](results/p99_other_marks.tsv)). Verified by a delegated trace, my own recomputation from the plotted tracks (panel A) and an [adversarial reimplementation](../../reviews/opus_redteam/README.md).
2. **On the depth (library-share) scale, H2AK119ub share moves toward active regulatory elements and their surrounding kilobases.** Control active sites gain +0.33 log2, positive on all four collection dates. The gain rises with the element's control H3K27ac level, from +0.08 in the lowest decile to +0.46 in the highest (panel D; level and H3K27ac change from different collection dates). It is nucleosomal and peaks 1–2 kb from accessible summits, with a smaller gain at the summits themselves. That argues against non-specific cutting of open chromatin. About half of it is already present at P12.
3. **Whether H3K27me3 domains lose H2AK119ub "specifically" is unresolved.** The answer depends on the comparator (panel C):
   - all quiet chromatin (dilution null): −0.001;
   - quiet chromatin at the same compartment score and distance from activity: −0.15 in A, +0.21 in B;
   - quiet chromatin of equal control density: −0.33 to −0.38;
   - the local ±250 kb surround: +0.08 to +0.16 ([specific/](specific/README.md)).

   **H3K27me3 share rises most where H2AK119ub rises.** Active sites gaining H2AK119ub gain more H3K27me3 share than active sites without a call: +1.14 vs +0.48, larger in all four pairs, including the two 2025-04-01 pairs that share no date with any H2AK119ub library. H3K27me3 share in its own domains falls (−0.24; −0.29 against unmarked chromatin, −0.21 scaled; −0.32 and −0.34 with independent region sets). A per-nucleus loss is not shown: in Conway's ESC data the domain share fell −0.58 and −0.36 while calibrated domain levels changed −0.12 and +0.23. At Hox, H3K27me3 share is unchanged (−0.07) while H2AK119ub (−0.63) and RING1B (−0.66) fall ([other_assays/](other_assays/README.md)).

   Under the dilution null, replicated loss beyond the scatter of count-matched quiet windows covers about 1% of domain fragments. Background models do not settle it. Two cerebellar IgG tracks from 2023 (provenance unconfirmed) are close to territory-shaped (0.95–1.37× in every class). Treating unmarked H2AK119ub reads as pure background leaves domain signal per background read unchanged (−0.004 log2). Any other background model adds an unknown ratio of background fractions between genotypes, equivalent to the per-nucleus scale. Expressed as the domains' share of the signal pool, background models range from −0.57 to +0.44 ([O5](../../memory/hypotheses.md), [check](logs/background_reference.log)). All four Hox clusters lose on every date.
4. **Quiet chromatin carries a reproducible, H2AK119ub-specific megabase pattern.**
   - The share rises within about 20 kb of active elements and falls with distance from them, to −0.29 beyond 500 kb (panel B).
   - 1 Mb maps agree between single collection dates at r = 0.91–0.96.
   - Losses fall on chemosensory and secretory gene clusters (Olfr, Vmn, Mup, Skint, Esp, Scgb). Gains fall in gene-poor regions holding long neuronal genes (Cadm2, Kcnip4, Pcdh9, Epha5).
   - Control density explains a quarter to a third of the map; the residuals still agree between disjoint date pairs (r 0.89–0.97). GC content and readable fraction explain 13%. A map built from intergenic quiet DNA alone agrees between dates at r 0.92–0.96, and H3K27me1 (other animals) moves the opposite way (r −0.60).
   - No independent regional link to RNA. The whole-quiet map predicts adult RNA decreases (−0.26, SE 0.04). For genes without their own gained H2AK119ub peak, however, the intergenic-only map gives −0.05 (SE 0.05). What remains is the gene-body association the lab already described ([log](logs/map_intergenic_rna_own.log)).
   - In the B compartment, megabases whose compartment score moves toward A in mutants keep H2AK119ub share (ρ ≈ 0.5).
5. **The absolute scale is unresolved.** Library shares cannot distinguish two cases. In one, total H2AK119ub rises about 12% and non-gaining chromatin stays unchanged. In the other, the total is constant and non-gaining chromatin loses about 11%. E. coli carry-over reads are abundant and evenly spread, but they come from one reagent pool whose dose varies about 170-fold between collection dates. Their tube-to-tube spread (0.38 log2) is too large. Mutant minus control is +0.23 (95% CI −0.08 to +0.53) for H2AK119ub and −0.29/−0.30 for H3K27me1, the control mark collected on other dates. Input per reaction may differ between genotypes. [spike/](spike/README.md).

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

"Readable" excludes assembly gaps and 50 bp bins that are mostly N in the laboratory's hard-masked mm10, which covers 45% of the autosomes. The genotype effect is the mean over collection dates of log2(mutant share / control share). The four adult H2AK119ub collection dates pair one or two controls with one or two mutants (sexes and ages differ between dates). Collection dates are the experimental units. A contrast between two classes is independent of any library-wide scale.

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
| Positive control: Conway Bap1-KO ESCs, same share method | domains minus quiet −0.43, −0.45; fly spike-in shows every class rising, domains least | [esc_control/](esc_control/README.md) |
| Lab normalization trace | script, factors, 99th-percentile composition, DiffBind defaults, reimplemented 1J/1M; Methods mismatch | [lab_trace/](lab_trace/README.md) |
| Held-out sizing of specific losses with count-matched quiet null | ~1% of domain fragments; Hox lose on every date | [specific/](specific/README.md) |
| Accessibility artifact | gain is mononucleosomal and peaks 1–2 kb from summits; subnucleosomal summit fragments −0.09 | [profiles](../temporal_order/results/summit_zone_effects.tsv) |
| Other marks as specificity controls | megabase pattern absent from H3K27ac (r −0.15), H3K27me1 (−0.50) and H3K4me3 (not reproducible) | [specific/](specific/README.md) |
| Enrichment-strength alternative for the megabase map | residuals after a density fit replicate at r 0.89–0.97 | [log](logs/map_density_residual.log) |

### What changed in my own reading during the day

* At 10:08 I wrote that the ESC-like pervasive prediction "failed" and that the non-gaining genome "moves as a block". Both statements were wrong and are withdrawn in the register. Shares cannot test a pervasive rise: in the ESC control the quiet share stays flat while the calibrated signal triples. Quiet chromatin is not a block; it follows distance from activity, compartment and density.
* The pooled domain-minus-quiet null (−0.001) averages opposite contrasts in A and B. I sent this pooled statement to Zara at 10:53 before the stratified results; the final handoff message will correct it.

## Interpretation and limits

* **Observation (strongly supported, relative scale).** Bap1 loss shifts H2AK119ub within the library toward active elements and their kilobase neighbourhoods, in proportion to element activity. H3K27me3 share rises most at active sites gaining H2AK119ub; its fall in domains is a share change whose per-nucleus meaning is unknown. Quiet chromatin far from activity, and especially B-compartment and chemosensory-cluster chromatin, loses share.
* **Methodological finding (verified three times).** The lab's percentile scale places a −0.28 offset on every mutant library, so on that scale every class without gains appears to lose H2AK119ub. A single unquantified immunoblot cannot decide between scales. The E. coli carry-over estimate (+0.23, 95% CI −0.08 to +0.53) is too noisy to decide the absolute change, and the H3K27me1 control (−0.29, −0.30) suggests unequal input between genotypes. No scale is privileged by these data.
* **Not established.** It is not established that Polycomb domains lose H2AK119ub per nucleus, that PRC1 is titrated away from them, or the direction of total change. RING1B and P12 H3K27me3 lose share at their targets relative to quiet chromatin (RING1B −0.42, H3K27me3 −0.54 after matching). The RING1B changes are ordered by control enrichment. A limiting PRC1 pool and a weaker mutant immunoprecipitation both predict that, so the pattern cannot count for or against the lab's model. After signal-fraction scaling, H3K27me3-only domains change −0.05. The Hox clusters (−0.34) and DiffBind-down sites (−0.20) still lose RING1B, and gained H2AK119ub sites gain it (+0.40), all in four of four pairs ([other_assays/](other_assays/README.md)). The last result agrees with the manuscript's Figure S2E.
* **Mappability caveat for the megabase map.** The 20 strongest loss megabases lie in the least-mappable 16% of the genome, and one same-date H3K27ac pair shares the loss tail. Treat the chemosensory-cluster losses as mappability-sensitive; the gains and the overall map survive the [red-team checks](../../reviews/opus_redteam/README.md).
* **Mechanistic hypothesis (untested).** Kilobase-scale accumulation that scales with activity fits ubiquitination by non-canonical PRC1 sampling active chromatin, normally erased by BAP1. Such complexes include the PCGF3/5–AUTS2 complexes described in neurons (Gao et al. 2014, [Nature 516:349](https://doi.org/10.1038/nature13921)). If total ubiquitin conjugate or PRC1 capacity were limiting, remote chromatin would lose. Neither step is measured here.

## Further tests that could decide it

1. Spike-in calibrated CUT&RUN (or CUT&RUN with a fixed nucleosome spike such as SNAP-CUTANA, if an H2AK119ub panel exists) on matched control and mutant nuclei counts, with replicate tubes per animal. This would decide the absolute scale.
2. Quantitative immunoblot or mass spectrometry of H2AK119ub/H2A with replicates able to detect a 10–15% change.
3. An IgG or no-antibody CUT&RUN from the same preparations, to measure the background component that shares cannot separate.
4. H3K9me3 profiles, or lamina association, at the chemosensory clusters that lose H2AK119ub share.

## Superseded statements in delegated reports

The agents' README files are kept as written. These statements in them were later revised. The [hypothesis register](../../memory/hypotheses.md) records each revision and its reason.

| Folder | Statement | Current reading |
|---|---|---|
| [other_assays/](other_assays/README.md) | Adult H3K27me3: "the diffuse spread into quiet chromatin that a pervasive, ESC-like redistribution would predict is not seen" | Withdrawn. The domain-minus-quiet contrast resembles the ESC value (−0.52, −0.25), and a flat quiet share cannot exclude a per-nucleus rise. |
| [lab_trace/](lab_trace/README.md), [esc_control/](esc_control/README.md) | The pervasive (ESC-like) prediction "failed" or the "pervasive prediction failed still stands" | Withdrawn. Shares cannot test a pervasive rise. |
| [reviews/opus_redteam/](../../reviews/opus_redteam/README.md) | The E. coli carry-over "points the other way" from the lab scale (+0.50 per date) | Superseded. The H3K27me3 control mark gave −0.29/−0.30, so equal input between genotypes fails and the carry-over cannot calibrate either scale. |
| [sensitivity/](sensitivity/README.md) | "Interpretation": H2AK119ub share is redistributed toward neighbourhoods of active elements and diluted far from them | Kept as an observation on the depth scale only; no absolute claim. |
| early O1 notes in the register | "The non-gaining genome moves as a block" | Withdrawn; quiet chromatin follows distance, compartment and density. |
| O3 follow-up in the register | Megabase map predicts RNA independently of genes' own peaks | Withdrawn after the own-peak refit (−0.05, SE 0.05). |
