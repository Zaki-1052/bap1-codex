# research/reviews/opus_audit/factcheck/code/build_factcheck.py
"""Write factcheck.tsv: one row per checked statement in the audited documents.

Columns: statement, location (R = OPUS_REPORT.md md5 48178eef, U = investigations/ub_composition/README.md md5 5f1544c4,
P = ub_composition/REPRODUCE.md md5 62774124, H = OPUS_HANDOFF.md md5 70ac6824, Reg = memory/hypotheses.md Opus section,
F = figure code or PNG), source (path relative to research/), status, severity, note, replacement.
Status: match | match_secondary (only a delegate README or the register states it) | partly | mismatch | no_source | derived | note.
Values were recomputed by code/recompute.py, code/panelB_composition.py and code/panelD_check.py (see logs/).
"""
import csv, sys
UB = "investigations/ub_composition/"
rows = []
def r(statement, location, source, status, note="", replacement="", severity=""):
    if status in ("mismatch", "partly") and not replacement:
        raise SystemExit(f"replacement text required: {statement}")
    rows.append(dict(statement=statement, location=location, source=source, status=status, severity=severity, note=note, replacement=replacement))

# ---------------- OPUS_REPORT.md, header ----------------
r("Took over at 09:54 UTC; session 4632e8ff-15b6-45b6-9a22-f3e59eb1bde7", "R l.4", "OPUS_HANDOFF.md (Takeover reconciliation 09:54 UTC)", "match")
r("I left Astra's STATUS, CONTINUATION, FINDINGS and memory files unchanged and added one pointer line to README", "R l.4",
  "git diff --stat d125803 9f8c747 (freeze commit): README.md +2, literature/README.md +2, memory/hypotheses.md +120, memory/opus_instructions.md +17 new (logs/extra_checks.log section 5)", "mismatch",
  "memory/hypotheses.md was appended (disclosed in the next sentence), memory/opus_instructions.md is new, and literature/README.md also gained a pointer line (handoff records it).",
  "I left Astra's STATUS, CONTINUATION, FINDINGS and memory/MEMORY.md unchanged. I appended an Opus section to memory/hypotheses.md, added memory/opus_instructions.md, and added one pointer line each to README.md and literature/README.md.", "minor")
r("Predictions for O1 and O2 were recorded before their outcomes; O3 and its follow-ups ... are post hoc", "R l.4", "memory/hypotheses.md O1 10:01, O2 10:17, O3 10:55, O4 13:47, O5 14:25", "partly",
  "True as far as it goes; O4 and O5, whose results feed finding 3, are not mentioned. Their predictions were recorded before computing.",
  "Predictions for O1 and O2 were recorded before their outcomes; O3 and its follow-ups were suggested by O1 results and are post hoc; O4 (13:47) and O5 (14:25) were checks on O1 whose predictions were recorded before computing.", "minor")
# ---------------- Finding 1 ----------------
r("Every plotted track has the same p99 of 50 bp bins: H2AK119ub 8.49, H3K27ac 33.71, H3K27me3 25.08", "R l.11; R l.110", UB + "results/p99_other_marks.tsv", "match",
  "1 distinct value over 12, 10 and 8 tracks; ATAC p99 varies 12.35-20.36.")
r("H2AK119ub offset -0.28 (-0.17 to -0.44)", "R l.13", UB + "results/lab_scale_effects.tsv; reviews/opus_redteam/results/claim1_gate_offsets.tsv", "match", "mean -0.2765 (readable autosomes) and -0.2758 (lab bin set)")
r("confirmed by three independent recomputations / Verified three times", "R l.13, l.109; U l.12", UB + "lab_trace/results/offset_summary.tsv; logs/verify_lab_scale.log; reviews/opus_redteam/results/claim1_gate_offsets.tsv", "match",
  "Three implementations on the same plotted tracks, not independent biological data (fresh-reader item 6).")
r("Control-defined classes account for 36-58% of it", "R l.13", "reviews/opus_redteam/results/claim1_gate_offsets.tsv", "match", "1 - (-0.178/-0.276) = 35.6%; 1 - (-0.116/-0.276) = 57.8%")
r("and mutant-gained peaks entering the top percentile for the rest", "R l.13", "reviews/opus_redteam/README.md claim 1", "match_secondary",
  "Inferred remainder. Excluding DiffBind-up peaks removes 75-100% (circular selection); the remainder was not measured separately.")
r("H3K27ac +0.16 (-0.04 to +0.35); H3K27me3 +0.24 (+0.16 to +0.37); date-paired +0.155/+0.236/+0.010", "R l.14-15, l.110", UB + "results/p99_other_marks_offsets.tsv", "match", "+0.1553 (-0.0416, +0.3455); +0.2363 (+0.1641, +0.3741); ATAC +0.0102")
r("The ATAC tracks were not normalized this way", "R l.16", UB + "results/p99_other_marks.tsv", "match", "ATAC p99 12.35-20.36")
r("Each shift runs opposite to the change at the mark's strongest peaks", "R l.17", UB + "results/date_effects.tsv; lab_trace/results/threshold_fractions.tsv", "match", "interpretation consistent with ub-up +0.71, H3K27ac active -0.23, H3K27me3 domains -0.25")
r("Chromatin without gains also loses share on the depth scale (about -0.16)", "R l.18", UB + "results/date_effects.tsv", "match", "me3_only -0.165, quiet -0.164")
r("The lab scale makes these losses two to three times larger", "R l.18", UB + "results/lab_scale_effects.tsv; results/date_effects.tsv", "match", "ratios 2.65 (domains), 2.66 (quiet), 2.28 (quiet genic), 3.20 (quiet intergenic)")
r("It also turns the flanks ... and the other H2AK119ub peaks from gains into losses", "R l.18", UB + "results/date_effects.tsv; results/lab_scale_effects.tsv", "match", "flank +0.161 -> -0.112; ub_other +0.199 -> -0.080")
r("Gained peaks +0.71 depth, +0.44 lab; lost peaks -0.51 and -0.79", "R l.19", UB + "results/date_effects.tsv; lab_trace/results/date_effects.tsv (lab_rnorm mean)", "mismatch",
  "+0.711, +0.445, -0.512 match; lab-scale lost peaks are -0.783 (-0.78). Register 12:47 repeats -0.79.",
  "Gained peaks are +0.71 on the depth scale and +0.44 on the lab scale; lost peaks −0.51 and −0.78.", "minor")
r("The script also differs from the Methods text", "R l.20", UB + "lab_trace/README.md; repos/astra-sources/research/bap1-paper.md l.499", "match_secondary", "no local-maxima step; 158-interval mask vs 271 peaks; chained runs")
# ---------------- Finding 2 ----------------
r("Control active sites gain +0.33, positive on all four adult collection dates", "R l.24, l.111", UB + "results/date_effects.tsv", "match", "+0.3296; dates +0.153, +0.515, +0.368, +0.282")
r("The gain rises from +0.08 to +0.46 across deciles of control H3K27ac", "R l.25, l.112; H", UB + "results/figure_panelD.tsv", "match", "+0.076 -> +0.456; replica in factcheck/panelD_check.tsv reproduces the table to 8e-17")
r("with level and change taken from different collection dates", "R l.25 (also 'held-out' in R l.112)", "factcheck/panelD_check.tsv; investigations/fragments/results/public_metadata.tsv", "partly",
  "True for the H3K27ac change. The H2AK119ub change uses all four ub dates; 2024-01-03 is also an H3K27ac date with the same sex, age (P68) and birth date, so in one of three splits level and ub change share animals. Dropping that ub pair in that split gives +0.066 -> +0.443; using only ub dates never used for H3K27ac gives +0.046 -> +0.419. The slope survives.",
  "The gain rises from +0.08 to +0.46 across deciles of control H3K27ac. The level comes from one H3K27ac collection date and the H3K27ac change from the other dates; the H2AK119ub change uses all four H2AK119ub dates, one of which (2024-01-03) shares animals with an H3K27ac date. Using only H2AK119ub dates that are never H3K27ac dates gives +0.05 to +0.42.", "minor")
r("The H3K27ac loss deepens in parallel, from -0.12 to -0.42", "R l.25", UB + "results/figure_panelD.tsv", "partly",
  "-0.42 is decile 9 (-0.416); the top decile is -0.382.",
  "The H3K27ac loss deepens in parallel, from −0.12 in the lowest decile to −0.42 in decile 9 (−0.38 in the top decile).", "minor")
r("The gain holds in every fragment-length class", "R l.26", "reviews/opus_redteam/results/claim2_decile_effects.tsv", "match", "sub +0.09 -> +0.50, mono +0.16 -> +0.54, di +0.15 -> +0.38 by control ac CPM decile")
r("and extends 1-2 kb beyond accessible summits", "R l.26", "investigations/temporal_order/results/summit_zone_effects.tsv; code/summit_profiles.py zone()", "partly",
  "Mononucleosomal ub share +0.25 (<150 bp), +0.42 (150-1,000 bp), +0.48 (1-2 kb), +0.38 (2-3 kb, edge of the +/-3 kb window). It peaks at 1-2 kb and has not ended at the window edge.",
  "The gain holds in every fragment-length class and is nucleosomal: it peaks 1–2 kb from accessible summits and is still +0.38 at 2–3 kb, the edge of the measured window.", "minor")
r("Cell autonomy cannot be tested: almost every element draws its accessibility mainly from granule nuclei", "R l.27", "reviews/opus_redteam/README.md claim 2 (17,813 of 17,831 CRE-overlapping elements)", "match_secondary", "applies to the 17,831 elements that overlap an atlas CRE, not all 19,050")
r("H3K27me1, measured in other animals, also rises with acetylation inside element bodies, but not in the surrounding kilobases", "R l.27", "reviews/opus_redteam/README.md claim 2", "match_secondary",
  "H3K27me1 dates (2024-08-12, 2024-10-25) share no date with H2AK119ub; 2024-08-12 is an H3K27ac date, so 'other animals' holds relative to H2AK119ub only.")
r("about 3,650 elements; P12 gain 0.42-0.48, H3K27ac loss -0.38 to -0.45; adult 0.83-1.13 and -1.02 to -1.59; 46% and 33%", "R l.28, l.122; H", "investigations/temporal_order/results/heldout_summary.tsv", "match",
  "n mean 3,647; P12 ub 0.423-0.481, ac -0.385 to -0.451; adult ub 0.830-1.133, ac -1.021 to -1.585; 45.7% and 32.9%")
# ---------------- Finding 3 ----------------
r("Pair table: active sites gaining H2AK119ub +1.08, +1.33, +1.14, +0.99; without a call +0.31, +0.94, +0.25, +0.40; means +1.14 vs +0.48", "R l.34-37, l.117; U l.20; H", UB + "other_assays/results/class_overlay_pair_effects.tsv (H3K27me3_adult active__up, active__none)", "match")
r("Pairs 3 and 4 were collected on 2025-04-01, which shares no date with any H2AK119ub library", "R l.39, l.117", "investigations/fragments/results/public_metadata.tsv", "match",
  "Pairs 1 and 2 (2024-01-03, 2024-07-25) share date, sex, age and birth date with H2AK119ub libraries, so probably the same animals.")
r("H3K27me3 domain share falls from about 34% to 29%; log2 -0.24; per pair -0.25, -0.29, -0.09, -0.32; three dates", "R l.40, l.116", UB + "other_assays/results/share_change_pp.tsv; other_assays/results/unit_effects.tsv", "match", "33.93% -> 28.81%; -0.2374; -0.253, -0.294, -0.086, -0.316")
r("Against unmarked chromatin it is -0.29, and -0.21 after signal-fraction scaling", "R l.40, l.116; U l.20; Reg 12:45", UB + "other_assays/results/key_numbers.tsv (me3_only_minus_quiet, adj_me3_only)", "mismatch",
  "-0.292 matches; the scaled value is -0.2047 (-0.20). The -0.21 comes from rounding the other_assays README's -0.205 a second time.",
  "Against unmarked chromatin it is −0.29, and −0.20 after signal-fraction scaling.", "minor")
r("The fall holds with region sets not called from these libraries: -0.32 with the 2022 peaks, -0.34 with P12 control peaks, and -0.17 with mutant-defined peaks", "R l.40; U l.20", UB + "results/me3_selection_check.tsv", "partly",
  "Values match (-0.319, -0.335, -0.172, means of 3 dates) but they are domain-minus-quiet contrasts with control active/bivalent bins removed, whose like-for-like baseline is -0.32 (adult control peaks, same check), not the -0.24 share or the -0.29 pair contrast beside them (fresh-reader item 16).",
  "The fall holds with region sets not called from these libraries. As domains minus unmarked chromatin by date, adult control peaks give −0.32, the 2022 peaks −0.32, P12 control peaks −0.34 and mutant-defined peaks −0.17.", "minor")
r("In Conway et al.'s ESC libraries the domain share fell -0.58 and -0.36 while the fly-calibrated domain level changed -0.12 and +0.23", "R l.41; Reg 13:51", UB + "esc_control/results/pair_effects.tsv (tri, all, esc, me3_only)", "mismatch",
  "Share -0.582 and -0.355 (-0.35); calibrated -0.123 and +0.227 are log2_rx (fly spike with input correction). The fly-only variant (log2_fly) gives -0.431 and -0.081.",
  "In Conway et al.'s ESC libraries the domain share fell −0.58 and −0.35 while the spike-calibrated domain level (fly reads with input correction) changed −0.12 and +0.23 (−0.43 and −0.08 without the input term).", "minor")
r("The depth scale (-0.25) and the lab's percentile scale (-0.04) disagree", "R l.42, l.137, l.140, l.165", UB + "results/lab_scale_other_marks.tsv (pooled tracks)", "match",
  "Pooled over libraries (-0.253, -0.039). The pair mean two lines earlier is -0.24; label the basis.")
r("The fall is not concentrated in domains that lose H2AK119ub", "R l.43", UB + "other_assays/README.md (H3K27me3-only x ub-down -0.21,-0.22,-0.00,-0.32 vs x no call -0.30,-0.40,-0.20,-0.34)", "match_secondary")
r("Astra found 1,897 small sub-peak increases", "R l.44; Reg 12:45", "investigations/polycomb/README.md l.81; investigations/polycomb/adult.md", "partly",
  "1,897/4,752 sites have significant increases; 1,685 of them stay below the reference endpoint; 53 of 54 new peaks are among them.",
  "Astra found significant H3K27me3 increases at 1,897 of 4,752 active H2AK119ub-gain sites, 1,685 of which stay below peak-level signal.", "minor")
r("Comparator table: all unmarked -0.001; intergenic -0.04; gene bodies +0.05", "R l.49-51; U l.15", UB + "results/date_effects.tsv", "match", "-0.0006, -0.038, +0.046")
r("Same compartment and distance: A -0.15, B +0.21", "R l.52-53; U l.16", UB + "compartment/matched_contrasts.tsv", "match", "-0.148 (4/4 negative), +0.212 (0/4)")
r("Unmarked chromatin of equal control density -0.33 to -0.38", "R l.54, l.127; U l.17", UB + "lab_trace/results/heldout_density_summary.tsv (me3_all vs quiet_strict5, deciles 4-6)", "match",
  "-0.333, -0.375, -0.358. Ratio of sums; domains = all late H3K27me3 peaks, not the me3_only class; panel C draws the split range -0.43 to -0.24. Register 11:08 gives -0.33 to -0.44 (adds the quiet_all comparison).")
r("Local +/-250 kb surround +0.08 to +0.16", "R l.55; U l.18", UB + "specific/README.md item 4", "match_secondary", "not plotted in panel C")
r("In controls 49% of H2AK119ub reads lie in unmarked chromatin, which is 70% of readable territory", "R l.57", UB + "results/igg_class_shares.tsv", "match", "48.8%, 69.9%")
r("Two cerebellar IgG tracks from 2023 put 69% of their reads there and are within 0.95-1.37x territory in every class", "R l.58; U l.22", UB + "results/igg_class_shares.tsv", "match",
  "ctrl 68.8%, mut 69.3%; ctrl enrichment 0.950 (flank) to 1.371 (bivalent) with quiet pooled (0.985); quiet genic alone is 0.942. The IgG tracks are not listed in manifests/inputs.tsv.")
r("If unmarked reads are treated as pure background, domain signal per background read is the same in both genotypes (-0.004 log2)", "R l.59; U l.22", UB + "results/background_reference.tsv; logs/background_reference.log", "match", "-0.0035 (pooled shares)")
r("Expressed as the domains' share of the signal pool, background models give anything from -0.57 to +0.44", "R l.60; U l.22", UB + "other_assays/results/key_numbers.tsv (adj_me3_only); results/igg_background_sweep.tsv", "partly",
  "-0.573 and +0.437 (b = 0.5) match, but the equal-fraction sweep continues to +0.71 at b = 0.55 and +1.46 at b = 0.60, inside the IgG-shape bound of 0.66 (mutant intergenic bound about 0.60). The admissible range is wider than stated.",
  "Expressed instead as the domains' share of the signal pool, background models give anything from −0.57 to above +1 (+0.44 at a background fraction of 0.5, +1.46 at 0.6), depending on the fractions assumed.", "minor")
r("The ESC value of -0.44 uses the comparator on which the cerebellum gives -0.001", "R l.61; U checks table (-0.43, -0.45)", UB + "esc_control/results/contrasts.tsv", "match", "-0.427, -0.452")
r("Hox: H2AK119ub share falls on every adult date (-0.63) and already at P12 (-0.45)", "R l.62, l.119; U l.20; figure_polycomb_data.tsv", UB + "other_assays/results/key_numbers.tsv (hox); results/hox_snr_check.tsv", "mismatch",
  "Adult -0.632 (6/6 pairs negative) matches; P12 is -0.4448 (-0.44), double-rounded from the README's -0.445.",
  "H2AK119ub share falls on every adult date (−0.63) and already at P12 (−0.44).", "minor")
r("Against their own +/-250 kb surroundings only HoxA and HoxB still fall", "R l.62", UB + "specific/results/hox_by_date.tsv (excess_local250, me3_peak_bins); logs/extra_checks.log section 7", "partly",
  "HoxA 4/4 dates negative (mean -0.29), HoxB 3/4 (mean -0.18), HoxD 3/4 but small (mean -0.06), HoxC mean -0.03. These use K27me3 peak bins in 200 kb windows, while the -0.63 uses GENCODE Hox spans +/-10 kb.",
  "Against their own ±250 kb surroundings HoxA (4/4 dates) and HoxB (3/4) still fall; HoxC and HoxD are within 0.15 of zero.", "minor")
r("RING1B falls -0.66 raw ... beyond that loss it is -0.34; H3K27me3 share at Hox unchanged (-0.07)", "R l.62, l.119", UB + "other_assays/results/key_numbers.tsv", "match",
  "-0.655, -0.343 (4/4), -0.0705 (2/4 negative). RING1B values average two mutants that settle_ctrl3 finds without Bap1 deletion (see note row).")
r("Only two Hox genes are detected in nuclear RNA, at low, unchanged counts", "R l.62", "investigations/rna/tables/salmon_adult_adjusted_genes.tsv; logs/extra_checks.log section 3", "match", "Hoxc9 baseMean 8.0, log2FC -0.21, padj 0.93; Hoxd11 7.3, -0.10, 0.97; 37 of 39 Hox genes not in the model")
r("After scaling, gained H2AK119ub sites gain RING1B (+0.40, 4/4 pairs); domains -0.05; ub-down -0.20", "R l.63, l.120, l.167", UB + "other_assays/results/key_numbers.tsv (adj_ov_up, adj_me3_only, adj_ov_down)", "match",
  "+0.397 (0/4 negative), -0.051 (2/4), -0.203 (4/4). Numerically correct as averages of the four labelled pairs; see RING1B note row.")
# ---------------- Finding 4 ----------------
r("The share rises within about 20 kb of active elements and falls ... to -0.29 beyond 500 kb", "R l.65, l.113 (+0.36 at 5-10 kb); Reg 10:53", UB + "sensitivity/results/distance_summary.tsv (quiet_only_no_diffbind, intergenic)", "mismatch",
  "+0.364 at 5-10 kb and +0.188 at 10-20 kb match; beyond 500 kb the source tables give -0.2848 (per date -0.248, -0.388, -0.290, -0.214). The sensitivity README table prints -0.29; its other six strata match the tables, and no results table holds -0.29 (logs/extra_checks.log section 9).",
  "The share rises within about 20 kb of active elements and falls with distance from them, to −0.28 beyond 500 kb.", "minor")
r("1 Mb maps agree between single dates (r 0.91-0.96), also from intergenic unmarked DNA alone (0.92-0.96)", "R l.66, l.114; U l.25, l.27", UB + "specific/results/regional_maps_correlations.tsv; logs/map_intergenic.log", "match", "0.910-0.964; 0.917-0.964")
r("Losses are strongest in the B compartment and at chemosensory gene clusters", "R l.67; U l.26", UB + "logs/compartment_summary.log; specific/results/extreme_1mb_bins_genes.tsv", "match_secondary")
r("The strongest losses lie in poorly mappable DNA, and one same-date H3K27ac pair shares them", "R l.67; U l.93", "reviews/opus_redteam/README.md claim 3", "match_secondary")
r("Density plus a background proxy explains 38-50% of the map", "R l.68", "reviews/opus_redteam/results/claim3_background_model.tsv (+k4 background)", "match",
  "R2 0.378-0.496. Other documents quote other models for 'variance explained': Opus density spline 25-37% (U l.27 'a quarter to a third', Reg 11:24, logs/map_density_residual.log); density only 28-31% (red team); density + all marks + low-MAPQ + readable 49-59% (Reg 12:02). Each is correct for its model; label the model wherever quoted.")
r("H3K27me1 from other animals moves the opposite way (r -0.60)", "R l.68", UB + "logs/map_intergenic.log", "match",
  "-0.602 on the intergenic-only map; the whole-unmarked map gives -0.50 (specific/results/regional_maps_correlations.tsv), which U l.80 calls 'absent'.")
r("For genes without their own gained peak, the intergenic-map slope is -0.05 (SE 0.05)", "R l.69, l.115; U l.28", UB + "results/map_intergenic_rna_own.tsv", "match", "-0.0479 (0.0519), n = 3,316")
r("E. coli: +0.23 (95% CI -0.08 to +0.53) for H2AK119ub; -0.29 and -0.30 for H3K27me1", "R l.71-72, l.121; U l.30", UB + "spike/results/expansion/mark_summary.tsv; date_differences.tsv", "match", "+0.225 (-0.077, +0.527); -0.292, -0.298")
r("H3K27me1 measured on other dates", "R l.72", "investigations/fragments/results/public_metadata.tsv", "match", "2024-08-12 and 2024-10-25; no H2AK119ub date")
r("The single unquantified immunoblot cannot decide either", "R l.73, l.164", "repos/astra-sources/research/bap1-paper.md l.114, l.499; reviews/opus_redteam/README.md", "match_secondary")
r("Spike-in calibrated studies in ESCs (Fursova 2021 Genes Dev; Conway 2021 Mol Cell) found a genome-wide rise in which Polycomb domains rose least", "R l.79", UB + "esc_control/README.md (domains x1.94, x2.40 least); literature/opus_novelty.md", "match_secondary", "DOIs not checked (external).")
# ---------------- Figures ----------------
r("Panel A: dots are the four collection dates", "R l.89; F figure_main.py", UB + "results/lab_scale_effects.tsv", "match", "Title '~0.28 from every class' is the mean; per date 0.17-0.44.")
r("Panel B: all bins outside control H3K27me3 peaks and DiffBind H2AK119ub peaks ... Beyond 5 kb the bins are unmarked chromatin", "R l.90; F figure_main.py panel B text", "factcheck/panelB_composition.tsv; sensitivity/code/summarize_variants.py (excl_ctrl_me3_and_diffbind_ub = lab not in {5,6,7} & ovl not in {1,2})", "mismatch",
  "Distance is measured to control H3K27ac peaks only, so every stratum keeps flank, other-ub-peak and active (ATAC/H3K4me3) bins and DiffBind invariant peaks: 35-42% of control fragments (23-31% of territory) in the 5-100 kb strata and 11-21% of fragments beyond 500 kb are not unmarked chromatin. Panel B intergenic reads +0.32 (5-10 kb) and -0.24 (>500 kb), while the text quotes the unmarked-only profile (+0.36, -0.28).",
  "Share change by distance to the nearest control H3K27ac peak, for all readable bins except control H3K27me3 peaks and DiffBind up/down H2AK119ub peaks. Distance is measured to H3K27ac peaks only, so every stratum also contains flank, other control ub-peak, ATAC/H3K4me3 and DiffBind-invariant bins (35–42% of control fragments between 5 and 100 kb). The unmarked-only profile quoted in the text (intergenic +0.36 at 5–10 kb, −0.28 beyond 500 kb) is in sensitivity/results/distance_summary.tsv.", "minor")
r("Panel C: domains minus each comparator, read from the underlying tables", "R l.91; F", UB + "code/figure_main.py", "match", "C omits the local +/-250 kb row of the text table and adds the ESC reference row.")
r("Panel D: level from one H3K27ac collection date and the H3K27ac change from the others", "R l.92; F", "factcheck/panelD_check.tsv", "match", "reproduced exactly (max diff 8e-17)")
r("Polycomb figure A-E: dots are same-date pairs; RING1B raw shares", "R l.99; F figure_polycomb.py", UB + "results/library_shares.tsv; investigations/fragments/results/public_metadata.tsv", "match",
  "Adult ub pairs are index pairs Ctrl_i/Mut_i; every pair shares a date; within 2024-07-25 and 2025-05-14 the pairing is by index only.")
r("F: domain share fall with region sets not called from the compared libraries", "R l.100", UB + "results/me3_selection_check.tsv", "match")
r("P12 H3K27me3: these libraries show a weak-IP pattern: quiet chromatin +0.20 while every bound class falls", "R l.101; Reg 12:57", UB + "other_assays/results/unit_effects.tsv; other_assays/README.md section 4; results/figure_polycomb_data.tsv", "mismatch",
  "In other_assays the 'bound' classes are ub_other + active + bivalent + me3_only (summarize_other.py l.34). Two of the four rise at both dates: other control ub peaks +0.13/+0.22/+0.21/+0.17 and active +0.12/+0.23/+0.26/+0.32 per pair. Domains fall at both dates (2023-08-15 -0.17/-0.11; 2024-12-06 -0.63/-0.45). Quiet rises only on 2024-12-06 (+0.42, +0.34; 2023-08-15 +0.03, -0.01), so the weak-IP signature (quiet up, bound aggregate down: -0.37, -0.26 vs -0.06, -0.00) belongs to one date. other_assays warns the pooled P12 mean is not stable. The scaled Hox result (-0.27, negative in 4/4 pairs) is unaffected (logs/extra_checks.log section 8).",
  "P12 H3K27me3. The 2024-12-06 pairs show a weak-IP-like pattern: quiet chromatin +0.38 while the peak classes together fall (−0.31), driven by H3K27me3-only domains (−0.54) and bivalent sites (−0.36). The 2023-08-15 pairs do not (quiet +0.01, peak classes −0.03), although their domains also fall (−0.14). At both dates other control H2AK119ub peaks and active sites gain share. After signal-fraction scaling, Hox H3K27me3 is still lower at P12 (−0.27, 4/4 pairs, −0.10 to −0.48).", "major")
r("After signal-fraction scaling, Hox H3K27me3 lower at P12 (-0.27, 4/4, -0.10 to -0.48); adult unchanged (-0.02)", "R l.101", UB + "results/hox_snr_check.tsv", "match", "-0.271 (-0.098 to -0.480); adult -0.016")
# ---------------- Findings table ----------------
r("Lab-scale offset -0.276 (dates -0.299, -0.435, -0.170, -0.200)", "R l.109; Reg 11:20 gives -0.172", "reviews/opus_redteam/results/claim1_gate_offsets.tsv vs results/lab_scale_effects.tsv", "partly",
  "Not a bin-set difference: the two implementations differ in the within-date averaging on the 2 v 2 dates. The red-team gate averages per-library log2 totals (2024-07-25 -0.1695, 2025-05-14 -0.2001); verify_lab_scale.py takes log2 of mean totals (-0.1722, -0.2002), which U l.66 and the register use. The 1 v 1 dates agree; both give mean -0.276 (logs/extra_checks.log section 1).",
  "−0.276 (dates −0.299, −0.435, −0.172, −0.200; log2 of mean totals per date)", "minor")
r("Adult H3K27me3 share: domains / ub-up sites / active / quiet = -0.24 / +0.56 / +0.64 / +0.06", "R l.116; Reg 12:45", UB + "other_assays/results/unit_effects.tsv", "mismatch",
  "-0.2374, +0.5548, +0.6410, +0.0547. ub-up and quiet were double-rounded from the README's +0.555 and +0.055.",
  "−0.24 / +0.55 / +0.64 / +0.05 (domains −0.29 vs quiet, −0.20 scaled; 4 pairs, 3 dates)", "minor")
r("H2AK119ub domains minus comparator -0.38 to +0.21 by comparator", "R l.118", "rows above", "match")
r("Hox ub/RING1B/H3K27me3 -0.63 / -0.66 (-0.34 scaled) / -0.07; RING1B scaled -0.05/-0.34/-0.20/+0.40", "R l.119-120", UB + "other_assays/results/key_numbers.tsv", "match")
# ---------------- What this changes ----------------
r("Methods line 499: percentile normalization applied to tracks, aggregate/metagene heatmaps and edgeR/limma region quantitation", "R l.126, l.159", "repos/astra-sources/research/bap1-paper.md l.499", "match")
r("The lab's deepTools matrices for the ChromHMM-state and DiffBind up/down heatmaps ... sample labels H2AK119ub{Ctrl,Mut}1-6", "R l.126", "/data/rs_256/genomewide_plots/*/matrix_*.gz headers (logs/extra_checks.log section 4); logs/track_md5_5_6.log", "partly",
  "The six Bullarda ChromHMM matrices and the three DiffBind matrices list Ctrl/Mut 1-6 (DiffBind via -ab/5ab copies; md5 of Ctrl5ab, Ctrl6-ab, Mut5-ab and Mut6-ab equal the plotted tracks). The four addison_ ChromHMM matrices list only Ctrl/Mut 1-4. All use the percentile tracks, so the conclusion holds.",
  "The lab's deepTools matrices for the ChromHMM-state and DiffBind up/down heatmaps were computed from these percentile-normalized tracks; their sample labels are H2AK119ub{Ctrl,Mut}1–6 (four earlier ChromHMM matrices use 1–4 only).", "note")
r("1J/1K reimplementation: lab -0.45, depth -0.15; unmarked windows -0.46 and -0.15; equal density 0.33-0.38", "R l.127", UB + "lab_trace/results/region_stats.tsv; heldout_density_summary.tsv", "match", "me3late rnorm -0.445, depth_q30u -0.146; quietwin -0.456, -0.151")
r("1M/1N reimplementation: median -0.48 (87%) lab, -0.20 (68%) depth; aggregate -0.31 vs -0.01", "R l.128", UB + "lab_trace/results/region_stats.tsv (pcgenes)", "match",
  "median and fraction use depth_all (-0.199, 68.1%); the aggregate -0.01 matches depth_q30u (-0.013; depth_all -0.002). q30u medians are -0.216 (69%).")
r("Active sites on the lab scale +0.06 at class level but survives at the strongest sites", "R l.129", UB + "results/lab_scale_effects.tsv; lab_trace/results/date_effects.tsv (ub_up lab +0.445)", "match")
r("Lab vs depth table: H3K27me3 active +0.84/+0.62, domains -0.04/-0.25; H3K27ac active -0.04/-0.23 (pooled)", "R l.136-138", UB + "results/lab_scale_other_marks.tsv", "match")
# ---------------- Literature ----------------
r("A delegated scan consulted 42 sources and opened 40", "R l.149; Reg 13:43", "literature/opus_novelty.md l.3", "match")
r("15 of them in full", "R l.149", "literature/opus_novelty.md access tags; logs/extra_checks.log section 6", "mismatch",
  "The note tags 10 distinct sources [F] (Loven, Egan, Reske, Parmar, Fursova, Kolovos, Conway, Campagne, Wang, Kang); csaw was read as a WebFetch summary. No source gives 15.",
  "Beyond it, a delegated scan consulted 42 sources and opened 40, 10 of them as grepped full text (literature/opus_novelty.md, with queries and the access level of each citation).", "minor")
r("Conway's fly-calibrated libraries show active sites rising most (x4.4-4.6 against x2.6-3.3 in quiet chromatin)", "R l.154; Reg 13:43", UB + "esc_control/README.md l.8; results/pair_effects.tsv (log2_rx)", "match", "x4.61/x4.36 vs x2.60/x3.29 on the rx scale (fly with input term)")
r("Fursova 1.5-2-fold; lab manuscript Figure 1G-I, S2A; Wang 2018, Campagne 2019, Kolovos 2020; Pengelly 2015, Illingworth 2015", "R l.153-155", "literature/opus_novelty.md", "match_secondary", "external papers not reopened")
# ---------------- Defence table ----------------
r("Last run's only RPKM inputs were the 2025-05-14 libraries; mutants divided by 1.16-1.20 more; -0.276 (17%); -0.435 (26%) on 2024-01-03", "R l.163", UB + "lab_trace/README.md; lab_trace/results/offset_summary.tsv", "match", "1.196 and 1.158; 2^-0.276 = 0.826; 2^-0.435 = 0.740")
r("DiffBind default library-size normalization = depth scale; domains -0.165, quiet -0.164", "R l.166", UB + "lab_trace/README.md section 4; results/date_effects.tsv", "match")
r("Held out, a same-size bottom tail measures -0.35 beyond the block, versus -0.57 for quiet windows", "R l.166", UB + "specific/README.md held-out table (global reference)", "partly",
  "Numbers match, but 'block' is the wording withdrawn in the register ('the non-gaining genome moves as a block'; fresh-reader item 9).",
  "Held out, a same-size bottom tail measures −0.35 beyond the average change of all unmarked chromatin, versus −0.57 for the same-size tail of unmarked windows.", "minor")
r("RING1B -0.34 and -0.20 after scaling at Hox and DiffBind-down (4/4); H3K27me3-only domains -0.05", "R l.167", UB + "other_assays/results/key_numbers.tsv", "match", "see RING1B note row")
# ---------------- Astra assessment ----------------
r("Quote: 'markers of the response, without established causal order'", "R l.175", "investigations/regulatory_dna/README.md l.6", "match")
r("Strand residual -0.161 [-0.384, +0.061]; CpG r 0.07; same 24 mice", "R l.176", "memory/hypotheses.md 04:14-04:45 and closing audit (.072)", "match_secondary")
# ---------------- Next tests ----------------
r("Telling 0% from +12% at a between-animal CV of about 10% needs roughly 11-12 animals per genotype", "R l.189", "derived; +12% = 2^0.16 (U l.30); logs/extra_checks.log section 2", "derived",
  "statsmodels TTestIndPower: d = 1.2, two-sided alpha 0.05, power 0.8 -> 11.9 per group (15.6 at power 0.9). The 10% CV is an assumption without a source file.")
r("Confirm the genotype of H2AK119ubLateCtrl3", "R l.192", "reviews/opus_audit/settle_ctrl3/README.md", "note", "Since the freeze, settle_ctrl3 estimates floxed-core retention 0.51 (likely Bap1 fl/+ with Math1-Cre).")
r("chr8 30-43 Mb is already listed as the Math1-Cre haplotype block; it also appears in most controls", "R l.194", "repos/mariner_hi-c/tads/cre_artifact_blacklist.bed (via CONTEXT.md); reviews/opus_redteam/README.md", "match_secondary", "red team: 10/10 mutants, 8/11 controls")
# ---------------- Advice and process ----------------
r("Fable 5.2 was consulted seven times", "R l.198", "reviews/opus_fable/README.md (8 rows); OPUS_HANDOFF.md l.29 ('eight consultations')", "mismatch",
  "The report's list covers consultations 1-7 and omits #8 (about 14:28, O5 IgG results).",
  "Fable 5.2 was consulted eight times: at takeover, after the first numbers, after O3, after the red team, twice during consolidation, on whether to run another test, and after the O5 IgG results.", "minor")
r("Its corrections withdrew five of my statements (list of five)", "R l.198-203", "reviews/opus_fable/README.md rows 3-8; memory/hypotheses.md 13:51 and 14:31", "partly",
  "Consultations 7 and 8 also withdrew 'H3K27me3 clearly falls/relocates from Polycomb domains', the IgG 'early Bap1 experiment' assumption, the -0.57 row of the comparator table and panel C, 'whether unmarked reads are signal or background decides it' and 'an IgG control would settle it'.",
  "Its corrections withdrew these statements of mine: \"ESC prediction failed\"; \"the non-gaining genome moves as a block\"; \"the percentile scale is least compatible with the E. coli estimate\"; \"not the diffuse ESC spread\"; \"H3K27me3 clearly falls from Polycomb domains\"; \"the lab scale hides the H3K27me3 domain loss\"; the assumption that the 2023 IgG tracks come from an early Bap1 experiment; and \"an IgG control would settle it\". It also moved the −0.57 signal-pool value out of the comparator table.", "minor")
r("The red-team agent withdrew two supporting arguments", "R l.206", "reviews/opus_redteam/README.md claim 1", "match_secondary")
r("A fresh-reader agent ... Its ten rewordings are applied", "R l.208", "reviews/opus_freshread/README.md (10 starred items)", "match", "Non-starred item 9 ('block') and item 16 (region-set juxtaposition) remain open; see rows above.")
r("Two of its web queries included the PI's surname and 'UC San Diego'", "R l.209", "literature/opus_novelty.md search log queries 4 and 5", "match", "query 4 has the surname, query 5 the institution")
r("Two subagents used broad pkill patterns, at about 10:19 and 13:00 UTC", "R l.210", UB + "spike/README.md l.296; other_assays/README.md l.304", "match_secondary")
r("Eleven agents' folders are under investigations/ub_composition/ and reviews/", "R l.211", "directory listing; OPUS_HANDOFF.md l.40", "partly",
  "Ten folders (verify, sensitivity, esc_control, lab_trace, specific, other_assays, spike; opus_redteam, opus_factcheck, opus_freshread); the eleventh agent (literature) wrote literature/opus_novelty.md.",
  "Delegated work: ten agents' folders are under investigations/ub_composition/ and reviews/, and the literature agent's note is literature/opus_novelty.md.", "minor")
r("Model provenance (16 turns on claude-opus-4-8) absent from the report", "R (omission); H l.29", "OPUS_HANDOFF.md l.29", "note",
  "The handoff and the planned final DM record it; the report names only Opus 5.5.",
  "Add under Advice and process: \"Model provenance: 736 assistant turns ran on claude-opus-5-5; 16 turns between 14:52 and 15:23 UTC ran on claude-opus-4-8 (waits, one Slack read, a link check and a figure view; no analysis or edits).\"")
r("RING1B statements (finding 3, tables, defence table)", "R l.62-63, l.119-120, l.141, l.167; U l.92", "reviews/opus_audit/settle_ctrl3/README.md (after the freeze)", "note",
  "Two of the four RING1B 'mutant' libraries (260810 idx2, idx4) show no Bap1 deletion. Every RING1B number averages them in; restatement by pair is assigned to another audit unit. Not checked here.")
r("H3K27me3 and H3K27ac tracks carry offsets of about +0.16 and +0.24 in mutants", "R l.132", UB + "results/p99_other_marks_offsets.tsv", "partly",
  "Values are correct but in reversed order of the marks named: H3K27ac +0.155, H3K27me3 +0.236. The sentence names H3K27me3 first.",
  "H3K27me3 and H3K27ac (Figures 2–3). These tracks carry offsets of about +0.24 (H3K27me3) and +0.16 (H3K27ac) in mutants, so changes away from the strongest peaks look more positive on the lab scale.", "minor")
r("Astra correction register items: Hi-C 1C/2E backgrounds, the §74 odds ratio, the §26 TET comparison, binomial DMR variance", "R l.177", "reviews/final/README.md; memory/hypotheses.md closing audit", "match_secondary")
r("Residual after density r 0.89-0.97", "R l.114; U l.27", UB + "logs/map_density_residual.log", "match", "0.891, 0.972, 0.943; the red-team residual with the background proxy is 0.94-0.97")
r("Two of four mutant libraries carry most of the raw RING1B difference", "R l.120", UB + "other_assays/README.md; reviews/opus_audit/settle_ctrl3/README.md", "match_secondary",
  "settle_ctrl3 later found that the other two 'mutants' (260810 idx2, idx4) show no Bap1 deletion, which explains this.")
r("ESC calibration variant behind 'share falls at flat calibrated levels'", "R l.41; U l.20; Reg 13:51", UB + "esc_control/results/pair_effects.tsv; logs/extra_checks.log section 10", "partly",
  "The calibrated domain levels -0.12/+0.23 use rx (fly reads with an input term). The fly-only variant gives -0.43/-0.08, a calibrated fall in rep1. The ESC example still shows that a share fall can exceed the calibrated change (rep2: share -0.35, calibrated -0.08 or +0.23), but 'flat calibrated levels' depends on the variant.",
  "A share fall of this size does not show a per-nucleus loss of the same size. In Conway et al.'s ESC libraries the domain share fell −0.58 and −0.35, while the spike-calibrated domain level changed −0.12 and +0.23 with Astra's input-corrected factor (−0.43 and −0.08 with fly reads alone).", "minor")
# ---------------- investigation README ----------------
r("Questions O1-O3 in the hypothesis register; REPRODUCE title 'Opus O1-O3'", "U l.4; P l.2", "memory/hypotheses.md; " + UB + "REPRODUCE.md steps 9-10 (O4, O5)", "partly",
  "The README and REPRODUCE include O4 and O5 results.", "U l.4: \"Questions O1–O5 in the hypothesis register.\" P l.2: \"# Rerunning the H2AK119ub composition study (Opus O1–O5)\"", "minor")
r("About half of it is already present at P12", "U l.13", "investigations/temporal_order/results/heldout_summary.tsv", "partly",
  "'It' reads as the class gain or slope; the 46%/33% refer to ~3,650 elements selected for adult ub-up and ac-down (fresh-reader item 14, not applied in U).",
  "At about 3,650 elements selected for the adult pattern, about half of the held-out adult H2AK119ub gain (46%) and a third of the H3K27ac loss (33%) are already present at P12.", "minor")
r("Control density explains a quarter to a third of the map", "U l.27", UB + "logs/map_density_residual.log", "match", "R2 0.246-0.370 (Opus spline). Differs by model from R l.68 (38-50%).")
r("Checks table: megabase pattern absent from H3K27ac (r -0.15), H3K27me1 (-0.50)", "U l.80", UB + "specific/results/regional_maps_correlations.tsv", "partly",
  "-0.50 is an anticorrelation, not absence; the report calls it 'moves the opposite way (r -0.60)' on the intergenic map.",
  "| Other marks as specificity controls | megabase pattern not shared by H3K27ac (r −0.15); H3K27me1 (other animals) moves the opposite way (r −0.50; −0.60 on the intergenic map); H3K4me3 not reproducible | [specific/](specific/README.md) |", "minor")
r("I sent this pooled statement to Zara at 10:53 ...; the final handoff message will correct it", "U l.86", "OPUS_HANDOFF.md Slack section (12:51 correction 1797684676.293359)", "mismatch",
  "The correction was sent at 12:51 UTC in the same thread.",
  "I sent this pooled statement to Zara at 10:53, before the stratified results, and corrected it in the same thread at 12:51 UTC.", "minor")
r("RING1B and P12 H3K27me3 lose share at their targets relative to quiet chromatin (RING1B -0.42, H3K27me3 -0.54 after matching)", "U l.92", UB + "compartment/matched_contrasts.tsv; other_assays/README.md section 4", "note",
  "Numbers match (-0.424, -0.537), but other_assays reports P12 H3K27me3 by date (pooled mean unstable) and two RING1B mutants lack the deletion (settle_ctrl3).")
r("Further test 3: IgG or no-antibody CUT&RUN ... to measure the background component that shares cannot separate", "U l.100", "memory/hypotheses.md 14:31 revision; R l.190", "partly",
  "Implies the IgG measures the background amount, which the 14:31 revision withdrew ('an IgG control gives the background's shape; its amount needs a yield reference').",
  "3. An IgG or no-antibody CUT&RUN processed beside each genotype's libraries, to measure the shape of the background. Its amount per nucleus still needs a yield reference, such as a spike-in or the per-nucleus ratio in test 2.", "minor")
r("Superseded table: 'The H3K27me3 control mark gave -0.29/-0.30'", "U l.111", UB + "spike/results/expansion/date_differences.tsv", "mismatch",
  "The E. coli control mark was H3K27me1.",
  "Superseded. The H3K27me1 control mark gave −0.29/−0.30, so equal input between genotypes fails and the carry-over cannot calibrate either scale.", "minor")
r("Superseded table covers delegate statements", "U l.105-114", UB + "lab_trace/README.md l.308-309", "note",
  "lab_trace l.308 also keeps \"The 'non-gaining genome moves as a block' summary holds for class averages\"; specific/ uses 'block' as its name for the global unmarked reference. Neither is listed.")
r("Class table depth and lab-scale values (active +0.330 ... me3_only -0.435)", "U l.60-66", UB + "results/date_effects.tsv; results/lab_scale_effects.tsv", "match", "all seven recomputed")
r("Territory shares 3.1/0.1/4.5/3.7/18.7/30.4/39.5%; 45% of autosomes masked", "U l.42-50", UB + "results/igg_class_shares.tsv (territory); logs/build_labels.log", "match")
# ---------------- REPRODUCE ----------------
r("Software versions (Python 3.12.16, numpy 2.3.5, pandas 2.3.3, pyarrow 20.0.0, scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2, bioframe 0.8.0, pyBigWig 0.3.30, samtools 1.22, bowtie2 2.5.4)", "P l.4", "live import in work/environments/astra and mariner_env (16:30 UTC)", "match")
r("Every script and path named in REPRODUCE exists", "P", "factcheck/links.tsv", "match", "all 23 named scripts found (align_me3.py under other_assays/code); jobs*.txt present")
r("Inputs are listed in manifests/inputs.tsv", "P l.6", "manifests/inputs.tsv", "partly",
  "The plotted tracks, PC1, Epi peaks and fragment parquets are listed; the 2023 IgG BigWigs used by code/igg_background.py are not.",
  "Add a row to manifests/inputs.tsv: \"Cerebellar IgG CUT&RUN (provenance unconfirmed) | unknown age | IgG raw coverage | /media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_{ctrl,mut}.bw | located, read only; ctrl also in /media/rs_256/pearson_corr | used by investigations/ub_composition/code/igg_background.py\"", "minor")
# ---------------- links ----------------
r("All relative links in R, U, P, H, research/README.md and reviews/opus_fable/README.md resolve", "all", "factcheck/links.tsv; logs/check_links.log", "match", "149 links and named paths: 144 relative links or paths all resolve (one checker false positive: align_me3.py lives in other_assays/code), 3 anchors resolve, 5 external links not checked")
# ---------------- register consistency ----------------
r("Register 10:31: ub gain by H3K27ac decile +0.06 -> +0.44, ac -0.06 -> -0.41 (held-out dates)", "Reg 10:31", "investigations/temporal_order/logs/level_strata.log vs results/figure_panelD.tsv", "note",
  "Different estimator from the panel D values used in R (+0.08 -> +0.46, -0.12 -> -0.42); both correct for their code.")
r("Register 11:08: density matching gives -0.33 to -0.44; 11:20: 0.33-0.38", "Reg 11:08, 11:20", UB + "lab_trace/results/heldout_density_summary.tsv", "note",
  "-0.44 comes from the quiet_all comparison (deciles 4-7); R uses quiet_strict5 (-0.33 to -0.38).")

out = sys.argv[1]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["statement", "location", "source", "status", "severity", "note", "replacement"], delimiter="\t")
    w.writeheader(); w.writerows(rows)
from collections import Counter
print(len(rows), "rows;", dict(Counter(x["status"] for x in rows)), "; severity", dict(Counter(x["severity"] for x in rows if x["severity"])))
