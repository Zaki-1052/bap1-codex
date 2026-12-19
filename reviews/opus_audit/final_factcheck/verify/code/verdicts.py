# research/reviews/opus_audit/final_factcheck/verify/code/verdicts.py
# Adversarial verification of the 70 issues in ../../issues.json.
# Writes ../verdicts.json and checks that every original quote still occurs exactly
# once in its target file, and that every corrected replacement keeps the quote's
# leading indentation, list marker or table pipe.
# Run: /data2/codex/work/environments/astra/bin/python -I verdicts.py
import hashlib
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
FC = HERE.parent.parent            # final_factcheck/
RESEARCH = FC.parent.parent.parent  # research/
FILES = {"OPUS_REPORT.md": RESEARCH / "OPUS_REPORT.md",
         "reviews/opus_audit/SUMMARY.md": RESEARCH / "reviews/opus_audit/SUMMARY.md"}

C, P = "confirmed", "partly"

# (id, verdict, reason, corrected_replacement or None)
V = [
("R01", P, "Scope confirmed: gst_young verifier GY1 gives the P13 (5 v 5) library-size bound as 9.6% / 7.6% / 13% of the three adult references (13.8% peak-relative); P12 alone untestable (2 v 2, min p 1/6); young batches pooled differ from zero (E_up stratified p 0.020-0.034 one-sided). But the replacement splices two statistics: +0.23 to +0.30 is gst_scale's held-out window enrichment E_up on other site sets (set C +0.31), whereas on gst_young's library-size scale at the 6,418 adult-up sites P12 is +0.065 (-0.31, +0.44). '10-14%' is not wrong (9.6% lib, 13.8% rel vs 250917) but mixes scales.",
 "At P13 (5 v 5) the effect at adult-up sites is at most about 8–13% of the adult effect on the library-size scale. P12 (2 v 2) cannot be tested alone; the two young batches together show a small held-out enrichment at adult-up windows (+0.14 to +0.21, against about +1.5 to +2.3 in held-out adult batches; stratified permutation p ≈ 0.02, one-sided)."),
("R02", P, "rederive_me3_compartment verifier: the +0.11 lower end is the auditor's PC1-sign grid (+0.109 to +0.134), reproduced; the verifier's own five variants give +0.13 to +0.21. So +0.11 is not an error; the defect is only the label 'quintile conventions'. Narrowing to +0.13 would drop a reproduced value.",
 "+0.21 (+0.11 to +0.21 across quintile and PC1-sign conventions)"),
("R03", P, "Numbers confirmed: figure_polycomb_data.tsv panel C raw ub-up mean +0.109 (min -0.219), 260430 pair -0.084; v2_ring1b_pooled mut3 raw -0.307; nine 260810 pairings +0.31 to +0.53, ctrl-ctrl -0.19 to +0.10; dedup peak-centred p1-p4 +0.320/+0.355/+0.250/+0.211. But the replacement misreads ring1b verifier section 2: the peak-centred gain is measured at the 5,190 RING1B peaks containing an H2AK119ub gain summit; peaks without ub change are only the centring reference. Also the item sits under 'Holds on every scale tested' while raw shares are not robust; primary should consider moving it or qualifying the heading.",
 "3. **RING1B gains at H2AK119ub-gained sites** after signal-fraction scaling: +0.42 on the three 260810 pairs (+0.40 on all four; the nine 260810 mutant–control pairings give +0.31 to +0.53, control–control −0.19 to +0.10). In independent deduplicated counts at the 5,190 RING1B peaks containing an H2AK119ub gain summit, centred on RING1B peaks without H2AK119ub change, all four pairs gain (+0.21 to +0.36; control–control −0.06 to 0.00). On raw shares it is not robust (260810 mean +0.11, one pair −0.22; 260430 pair −0.08)."),
("R04", P, "offset_marks/offsets.tsv (plotted): H2A.Z pooled -0.221, run-paired -0.268; H3K36me3 pooled only -0.192; MeCP2-GST 16-track pooled -0.211, batch-paired -0.323, without 260404 -0.105. Confirmed. But P12 H2AK119ub -0.17 in the table is also the pooled value (paired -0.175 -> -0.18), so the replacement header wrongly implies it is paired. P12 H3K27me3 +0.30 is paired (pooled +0.28); H2A.Zub -0.29 either way.",
 "   - Offsets relative to read depth (paired by collection date or sequencing run, except H2A.Z, H3K36me3, MeCP2-GST and P12 H2AK119ub, which are pooled over libraries; paired, H2A.Z is −0.27, MeCP2-GST −0.32 (−0.11 without the single 260404 pair) and P12 H2AK119ub −0.18):"),
("R05", P, "offset_marks README has no test of peak direction (no 'opposite'/'strongest'). Shown for H2AK119ub, H3K27ac, H3K27me3 (hypotheses O1 11:32) and MeCP2-GST (gst_scale verify: UP windows 39% and 57% of the offset). But 'the other marks were not checked' is too broad for the two P12 rows: other_assays/O1 report P12 ub-up share +0.34 (offset -0.17) and P12 H3K27me3 domains falling in all pairs (offset +0.30), consistent in direction though not tested as a top-percentile mechanism. Unchecked: H2A.Z, H2A.Zub, H3K36me3.",
 "For H2AK119ub, H3K27ac, H3K27me3 and MeCP2-GST the offset runs opposite to the change at the mark's strongest peaks. For P12 H2AK119ub and H3K27me3 the class-share changes (gained peaks up, domains down) point the same way but were not tested against the percentile; H2A.Z, H2A.Zub and H3K36me3 were not checked."),
("R06", C, "offset_marks README: CTCF splits into two runs; adult GST is one 16-track run across three batches; P12/P13/adult GST p99 differ (7.44, 9.77, 9.58). Signatures: 220 of 238 plotted tracks on the 0.01 grid; 12 ATAC + 2 P12 H3K4me3 RPKM-like + 4 averaged proxies = 18. Recounted from signatures.tsv: 220 at frac > 0.99 (four RING1B tracks sit at 0.997).", None),
("R07", C, "norm_compare class_effects_summary.tsv: DiffBind-down is positive under IgG1 and IgG2 q0.01/q0.05 (+0.067 to +0.068) and territory q0.01/q0.05 (+0.142, +0.052): 6 of 22 variants, so 16 lose; Hox positive only at territory q0.01 (+0.031), 21 of 22 lose; across IgG+uniform 1-5% bounds Hox -0.06 to +0.03. All 13 non-bound variants lose. Replacement accurate.", None),
("R08", C, "other_assays unit_effects.tsv: adult H3K27me3 me3_only dates -0.253, -0.294, -0.201 (mean -0.249, 3/3 negative); pairs add -0.086 and -0.316 (mean -0.237). code_delegates_2 verifier: date [-0.365, -0.134], library [-0.507, +0.032]. Replacement consistent with line 109 (depth -0.25).", None),
("R09", C, "specific README item 7: -0.35 is the held-out bottom tail of the DiffBind consensus sized like the down set, beyond the block; -0.57 is the same-size tail of count-matched quiet windows. Item 2: me3-only domains 5% tail -0.67 vs -0.61, difference -0.06. Report attributes -0.35 to domains, wrongly.", None),
("R10", C, "crossmark CM5 table: all-site S7A genotype on PC1 (|r| 0.91), S7C genotype on PC2 with date R2 0.79 on PC1; diffbind_runs DR4: P12 H2AK119ub PC1 = collection run, PC2 = genotype; P12 H3K27ac and H3K27me3 genotype on PC1. Replacement accurate.", None),
("R11", C, "parmar_method verify PM1 and line 71: 'The inheritance remains an inference, not a verified fact'; register PM marks it inferred.", None),
("R12", P, "snp_blocks verifier SNP1: FWER<0.05 windows chr8:33-71 only (28); tight Cre linkage from about 47.5 Mb; RNA OR 1.62, exact CI 0.77-3.08, 'underpowered, not a null'; Hox/chemosensory not rechecked by the verifier (auditor only). Confirmed. Small inaccuracy kept in the replacement: the lab list does cover the 175 kb insertion site chr8:49.66-49.835 inside the core, so 'outside the list' needs that exception. The verifier also found the core has an excess of H2AK119ub up calls per tested peak that follows Bap1 genotype, not the haplotype (n = 1 carrier control).",
 "only chr8 tracks genotype (associated windows chr8:33–71 Mb; the tightly Math1-Cre-linked core, about 47.5–69 Mb, lies outside the lab's Cre exclusion list except for the 175 kb insertion site). It does not explain the megabase map, Hox or chemosensory results; an RNA enrichment in the core is not detected but not excluded (OR 1.62, 95% CI 0.77–3.08)."),
("R13", C, "snp_blocks verifier proposed correction 1: 'Recommend flagging chr8:30-72 for genotype contrasts'; 69-71 Mb 24-25/25 mutants vs 11/25 controls (flank-like pattern, like the 30-43 block the list already covers); 44-46 Mb uninformative. Lab list covers 30-43 and 49.66-49.835, so 43-72 completes it.", None),
("R14", C, "git log --diff-filter=A d125803..HEAD -- memory/: memory/opus_instructions.md (9f8c747, 16:04) and memory/pi_notes.md (fe52307, 19:27) only; d125803 is Astra's last commit (08:45). hypotheses.md is modified, not added.", None),
("R14b", C, "Same git evidence; the line repeats hypotheses.md, already covered by the bullet above. Deletion is correct.", None),
("R28", C, "git diff --stat --diff-filter=M d125803..HEAD: README.md +2, literature/README.md +2, manifests/inputs.tsv +10, manifests/retained_files.tsv +4, memory/hypotheses.md +162; no other Astra file modified.", None),
("R27", P, "ring1b_propagation README table: -0.08 vs -0.77 is the compartment-matched domains-minus-quiet only; raw Hox group means are -0.38 vs -0.93; verifier section 3: heterogeneity tracks R_quiet (1.04, 0.91, 0.59, 0.70; r 0.86 raw Hox), 'dominated by mut3 and p4', drop group means. Confirmed. But the replacement's per-pair list shows p2 raw Hox -0.69, which contradicts 'driven by mut3 and the 260430 pair'; p2 involves ctrl2, whose Hox enrichment is 60.8 vs 39.3/40.2 in the other 260810 controls (verifier).",
 "  - Raw values (Hox −0.66, domains −0.42) track each pair's signal fraction (R_quiet 1.04, 0.91, 0.59, 0.70; r 0.86 with raw Hox): raw Hox is −0.07, −0.69, −1.29 and −0.58 by pair, and the compartment-matched domain contrast +0.23, −0.38, −1.16 and −0.39. The largest losses are in mut3 and the 260430 pair; the p2 Hox loss also reflects ctrl2's high Hox enrichment (60.8 against about 40 in the other 260810 controls)."),
("R29", P, "Problem right: snp_blocks pairwise_concordance matches H2AK119ubLateCtrl3 = RNAseqLateCtrl6 by SNPs; H3K27me3LateCtrl2 is not in the SNP panel, so its link rests on the '240725 ctrl-1' label and Cre footprint (provenance: 'probable'). But the replacement drops H2A.Z: provenance README lists three ctrl-1 libraries (H2AK119ub, H3K27me3, H2A.Z ctrl_1, Cre footprint 72.6 vs controls 30.4-47.4), also label-inferred.",
 "The 2024-07-25 Cre-positive control is the same animal in H2AK119ub and RNA (matched by SNPs) and probably also gave the H3K27me3 and H2A.Z 'ctrl-1' libraries (shared label and Cre carriage; not tested with SNPs)."),
("R30", C, "igg_new verifier IGG3/IGG6 and table: 1 Mb SD 0.112 masked vs 0.364 unmasked; Pearson with map -0.028 masked, -0.011 unmasked.", None),
("R31", C, "astra_timing verifier AT2 partly confirmed: sign reversal follows from the control ratio's sign reversal (-1.160 P12, +2.893 adult); 'constant fraction' not established; whether it differs by age depends on statistic and background.", None),
("R32", C, "ring1b verifier section 4: lab 3rep file 789/1,061; RLE 1,926/1,112 (auditor 1,923/1,112); duplicates collapsed lib-size 542/435, RLE 1,426/659; 'lost > gained requires both library-size factors and retained duplicates'.", None),
("S36", C, "Same evidence as R32; SUMMARY line 83 quote present once.", None),
("R33", C, "Original is defensible (not an error), replacement is a consistency fix and accurate: 'borderline' evidence is also 'not established', and ring1b verifier section 3 calls scaled ub-down borderline (mutant pairings -0.04 to -0.49 vs ctrl-ctrl +0.19, +0.09, -0.10). Apply for consistency with section C.", None),
("R15", C, "38 unit folders have a final verify/README.md (align_filters finished about 22:45; final_factcheck excluded; settle_ctrl3 and leave_ctrl3_out have none). Workflows: wf_1114ba55-18d (14 units), wf_c13ee81b-e2b (3), wf_a5ae2057-db2 (4), wf_599abe58-000 (wave 4; the remaining 15 units by subtraction, 7 named in handoff f0fd1ed), wf_2b342101-788 (fix_rerun), wf_77fea8a3-830 (docfix) per register and handoff f0fd1ed/e5fa0e6; then wf_3a8e1447-972. 38 x 2 = 76 agents.", None),
("R16", P, "Register S1/S2, hypotheses A1 and commit d92605b (16:19) record both claims at 16:18; Ctrl3 accepted as intact 19:30; RING1B withdrawn 19:58; pi_notes puts the RING1B report to Zara at about 19:35; Fable consultation 9 says 'withdrawn the same day'. No record of when the Ctrl3 claim reached Zara. 'Within about 30 minutes' holds for RING1B only, measured from the 19:35 report, not from the 16:18 claim; the fact-checker's 'made 16:18' for Ctrl3 alone hides that RING1B was also made then.",
 "  - Two claims reported to Zara during the audit were withdrawn the same day. Both were recorded at 16:18: Ctrl3 'probably heterozygous' (withdrawn 19:30 after the PI's note) and RING1B 'two mutants not deleted' (reported to Zara as a conflict with the PI's note at about 19:35, withdrawn 19:58)."),
("R17", P, "crossmark CM2: direction holds; 13-18 up per down against closure and remote (>=50 kb) references; gain regional (peaks +0.69, 5-20 kb flanks +0.71, >=50 kb +0.22). Confirmed. Qualifier missing: the verifier calls the 5-20 kb neighbourhood non-neutral (it carries the phenotype), tried one flank geometry, and against it calls still run 646 up / 192 down, with median -0.05.",
 "2. **H3K27me3 rises inside control active peaks (Figure 4C).** Against closure and remote references there are 13–18 gains per loss, concentrated at peaks that lose H3K27ac. The gain is regional: 5–20 kb flanks gain as much (+0.71 vs +0.69 log2 share), and against that neighbourhood, which itself carries the change, the median per-peak change is −0.05, so there is no peak-specific excess."),
("R18", P, "crossmark CM1: excess +0.080 over flank, +0.105 remote, +0.147 closure, mainly 2025-04-01 (+0.21 over flank; +0.05, -0.02 other dates). Calls up: local flank 98 / 374 with date, remote 73 / 380; but closure, also a bulk reference, gives 282 / 541. 'Bulk references' must be narrowed to local-flank and remote.",
 "\"Euchromatinized\" overstates a specific excess of about +0.1 log2 share (+0.08 to +0.15 by reference), carried mainly by one collection date; against local-flank or remote references 73–98 peaks remain called up (374–380 with a date term)."),
("R19", C, "code_delegates_2 verifier CD2-1: library-level [-0.1195, +0.1198]; lower bound / ESC mean (-0.4395) = 27%.", None),
("R20", C, "fix_rerun README: temporal.py now uses held-out-date adult controls (code_main section 3: it used all adult controls, including the selection dates); level_strata.py: 'the H3K27ac stratifier and H3K27ac change are now held out'. Register M1 matches. level_strata is activity scaling, not timing.", None),
("R21", C, "me3_matching README line 29 and table section 6: low-acetylation ub-up classes raw change 0.90-1.05; 'up - none' per pair 0.68-1.14 (class means about 0.71-1.01). +0.7 to +1.0 is the excess over no-call bins.", None),
("R22", C, "factcheck verify FC3: disjoint curve +0.046 -> +0.419 also removes 2024-01-03 from splits sharing nothing; that date's gain is above the others (decile 10 +0.57 vs +0.42); shared-animal part about 0.002.", None),
("R23", C, "factcheck README 'What I could not check': 10% CV has no source; 11.9 per group at d = 1.2 reproduces. freshread section 5 says 'Assume a between-animal CV of about 10%'.", None),
("R24", P, "Problem right (sensitivity README; hypotheses 11:08 withdrawal 2: near-element unmarked chromatin +0.36, flanks +0.16). The replacement's 'force the total down' is inaccurate: on the depth scale every library's total is fixed; gains take a larger share of it, so the share left for the rest falls on average.",
 "6. **On the depth scale, chromatin without gains loses share on average, because the gains take a larger share of a fixed total.**"),
("R25", C, "docfix verify check 1 item 2 and v2_ring1b_pooled.tsv: mean over three controls mut1 -0.274, mut2 -0.351; vs pooled_mean_shares -0.299, -0.375, -0.676; controls vs pooled other two -0.253, +0.325, -0.124.", None),
("R26", C, "genotype_sweep_dna_hic_rna verify 'Verdict in one paragraph': 50 rows rechecked (16 evoC, 8 deep EM, 12 Hi-C, 14 adult RNA); 10 P11/P12 RNA, 4 pilot EM, 4 pilot WGBS not rechecked.", None),
("S01", P, "As R01: P13 bound 8-13% (lib) confirmed; P12 and pooled-young statements confirmed, but '+0.23 to +0.30' (in the problem text) is the E_up window statistic, and p is one-sided; replacement itself is accurate except it omits that the pooled-young evidence is relative enrichment.",
 "Young effect is weak: P13 at most about 8–13% of adult at adult-up sites (library-size scale); not a power artefact. P12 (2 v 2) cannot be tested alone; the two young batches together show a small held-out enrichment (stratified permutation p ≈ 0.02, one-sided)."),
("S02", P, "gst_young verify README 21:18 and gst_runs 21:24, before SUMMARY's last commit (22:08). gst_runs G2, G3, G4, G6 confirmed; but G1 (Feb and Aug tables are the same 14 libraries, quoted in the same SUMMARY row) is a note 'not re-verified in full': 'Feb library identity remains inferred'.",
 "[gst_young](gst_young/README.md) verified with the bound corrected; [gst_runs](gst_runs/README.md) verified (the February table's library identity is inferred)"),
("S03", C, "Verifier README 21:11; 50 of 68 rows rechecked; replacement accurate.", None),
("S04", P, "Problem right (all three tagged verifiers finished 21:11-21:24; AF absent from SUMMARY). The replacement is now stale: align_filters verify README is final (written 22:41, 'Work ran 21:48-22:45'): P12 H2AK119ub real fragment-counted DiffBind 2,044 calls (1,884 up / 160 down) vs 2,838; RING1B 1,850 -> 1,310 after pair-aware deduplication.",
 "- **Pending verifiers:** none. The last, align_filters (register row AF; finished about 22:45 UTC), confirmed that DiffBind summit counting counts each mate as a read: P12 H2AK119ub gives 2,044 calls (1,884 up / 160 down) with fragment counting against 2,838, and RING1B calls fall from 1,850 to 1,310 after deduplication."),
("S05", C, "atac_counts verify AC5: real read counting adds 6-8% of calls under every library-size definition; exact doubling +10.0%.", None),
("S06", P, "Problem real; no literal replacement of the quoted fragment can fix it (corrected_replacement is the unchanged quote, so a paste is a no-op). Manual edit: SUMMARY line 86 is blank between the table row at line 85 and the S6A-C row at 87, so the row renders as a separate header-less paragraph. No literal text replacement for the quoted fragment can remove a preceding newline; the edit is: replace the two-line sequence '| ChIPseeker window | ±1 kb promoter window (not the default ±3 kb), unstated | Verified |' + blank line + '| S6A–C' with the same lines without the blank line (i.e. delete line 86). The row text also needs S05 and S07.",
 "| S6A–C, 4K/4L (ATAC counts) | Text uses the full-peak table"),
("S07", C, "atac_counts verify AC1: 726 of 80,061 (0.9%) windows wider, up to 1,336 bp; 55 up and 30 down in 4K/4L BEDs; legends state no counts.", None),
("S08", C, "norm_compare verify N2 suggested wording: '-0.28 to +0.38 for non-background methods; +0.65 including the unsupported background bounds'. Break-even 1.07-1.15x = +0.10 to +0.20 log2 lies inside both.", None),
("S09", C, "As R11 (parmar_method verify line 71).", None),
("S10", C, "As R10. Replacement accurate.", None),
("S11", C, "Recomputed from other_assays unit_effects.tsv: pairs -0.237 -> -0.218, dates -0.249 -> -0.227; domains-minus-quiet pairs -0.292 -> -0.237, dates -0.320 -> -0.251. No source gives -0.17 for this quantity.", None),
("S12", C, "fix_rerun number_changes.tsv adj_ov_up +0.397, 260810 pairs +0.417.", None),
("S13", C, "factcheck verify FC1 table: 2024-12-06 quiet +0.42/+0.34 but other ub +0.21/+0.17 and active +0.26/+0.32 rise; 2023-08-15 quiet +0.03/-0.01.", None),
("S14", C, "igg_new README / register I1: background-fraction change explains at most 28-44% of map variance; IgG flat only after masking (SD 0.11 vs 0.36).", None),
("S15", P, "As R18: 73-98 / 374-380 holds for local-flank and remote references only; closure gives 282 / 541.",
 "so 'heterochromatin became euchromatinized' overstates a specific excess of about +0.1 (+0.08 to +0.15 by reference), carried mainly by the 2025-04-01 pair; against local-flank or remote references 73–98 peaks remain called up (374–380 with a date term)"),
("S16", P, "As R17: add that the 5-20 kb reference is itself non-neutral and the median against it is -0.05.",
 "Direction stands under every reference (about 13–18 up per down against closure and remote references); the gain is regional, as large in 5–20 kb flanks (+0.71 vs +0.69; median −0.05 against that neighbourhood), so it is not peak-specific"),
("S17", C, "hic_outside_note verify HO1 partly confirmed: replacement counts not supported; spline-corrected rerun +10%, +14% adult, -15%, -18% P13; other configurations give adult 400/183 to 539/262 vs 492/229, so the sign is not identified.", None),
("S18", C, "hic_outside_note verify HO2: union exactly raw count >= 12 in either genotype; 305 control-only edges 98.4% weakened; matched-n 68-70% weakened vs 76%; 3/3 cKO below 3/3 controls.", None),
("S19", P, "norm_literature verify NL1 correction 2: percentile scale equals asserting x = -0.276 (17.4% fewer total reads per genome); 'violate' not demonstrated; end-added spike does not select the percentile scale. Confirmed, but the replacement's '17% less total signal' is the H2AK119ub offset only (other marks differ, e.g. H3K27me3 +0.24).",
 "But that limitation does not favour the percentile scale over other relative scales: the percentile rule removes lysis only by assuming top-peak height is invariant, which for H2AK119ub amounts to asserting 17% less total signal per genome in mutants, an untested assumption."),
("S20", P, "Problem partly wrong: 'about 40 islands' does have a source in the verifier (meth_result4 verify R4-4: island 5mC sex calls 42-46 against null 4-13; TSS 0-13 vs 0-3; gene bodies 1-4 vs 0). The 13-45 range in the replacement is the auditor's, superseded by the verifier. What SUMMARY omits is the TSS and gene excess and 'small, not shown absent'.",
 "(autosomal sex effects small but not absent: about 42–46 CpG-island, up to 13 TSS and 1–4 gene-body 5mC calls against 0–13 for null contrasts)"),
("S21", P, "As R12: add that the Cre list covers the 175 kb insertion site inside the core.",
 "Only chr8 tracks genotype (associated windows chr8:33–71 Mb; the tightly Math1-Cre-linked core, about 47.5–69 Mb, lies outside the lab's Cre exclusion list except for the 175 kb insertion site). It does not explain the megabase map, Hox or chemosensory results; an RNA enrichment in the core is not detected but not excluded (OR 1.62, 95% CI 0.77–3.08)."),
("S22", C, "As R15: 38 units with verifiers, six workflows before the fact-check.", None),
("S23", P, "'21:xx' is an unfilled placeholder; verifier reports arrived until about 22:45 (align_filters verify README written 22:41, 'Work ran 21:48-22:45'). The fact-checker's replacement is an instruction; a literal is given here. Primary may substitute the closing commit time.",
 "Opus closing audit, December 19, 2026, from 16:00 UTC (last verifier report about 22:45 UTC)."),
("S24", P, "gst_scale verify GS1: per-batch depth medians are negative in each batch (share -0.097/-0.077/-0.212 auditor, -0.101/-0.094/-0.208 verifier; RPKM -0.119/-0.043/-0.281, i.e. -0.04 to -0.28) but none resolved within batch; pooled 8 v 8 -0.117, stratified p 0.020 one-sided. SUMMARY's '-0.08 to -0.21' is the auditor's share-scale values, so 'depth scales' should read 'share scale'; the omission is the 'not resolved' qualifier. The replacement's '-0.09' lower end mixes in the verifier's read-share value; keep one source.",
 "(−0.08 to −0.21 by batch on the read-share scale, negative in each but not resolved within any batch; pooled about −0.11 to −0.12, stratified permutation p = 0.02 one-sided)"),
("S25", C, "As R19 (27%).", None),
("S26", C, "genotype_sweep_chromatin verify GSC-2: Atoh1 ratio 5.08 vs controls 2.77-4.23, mutants 11.2-14.9; 'Little Cre DNA should read low Cre-transgene signal'. snp_blocks verify SNP2: Cre reads 0.315 of other mutants per autosomal read; DNA a mixture.", None),
("S27", C, "diffbind_runs verify line 45: full peaks 7,144 vs 3,193 (2.24) P12 and 4,811 vs 2,293 (2.10) adult.", None),
("S28", C, "meth_result4 verify: information-only obs/exp shores 1.23, islands 0.51, TSS 0.27; closes only with control methylation added.", None),
("S29", C, "As R06.", None),
("S30", P, "ring1b verify section 3: heterogeneity tracks R_quiet; 'dominated by mut3 and p4'. Confirmed; wording unified with R27 (p2 raw Hox -0.69 involves the outlier ctrl2).",
 "Raw losses track each pair's signal fraction (R_quiet 1.04, 0.91, 0.59, 0.70; r 0.86 with raw Hox), largest in mut3 and the 260430 pair; the p2 Hox loss also reflects ctrl2's high Hox enrichment."),
("S31", C, "number_changes.tsv: 45.7% -> 45.0% and 32.9% -> 33.5%.", None),
("S32", P, "As R29: add H2A.Z ctrl_1 (same label, Cre footprint 72.6 vs controls 30.4-47.4).",
 "appears in H2AK119ub (Ctrl3) and adult RNA (Ctrl6, which expresses cre; matched by SNPs), and probably in H3K27me3 (Ctrl2) and H2A.Z (ctrl_1) (shared label and Cre carriage)."),
("S33", C, "bap1-paper.md line 499: 'small, generally requiring corrections of less than 10%' and 'the scaling is not compensating for a global shift in modification abundance'. Replacement quotes accurately.", None),
("S34", C, "offset_consumers verify OC-Q2: Figure1_compute.ipynb lines 74-75 say f1_correlations is a legacy table that isn't used; downgrade to note. The row's Status cell ('Verified') may also be changed to 'Note'.", None),
("S35", C, "As R31 (AT2).", None),
]


def lead(s):
    """Leading whitespace plus list marker / table pipe of a line."""
    i = len(s) - len(s.lstrip(" "))
    rest = s[i:]
    for m in ("- ", "| "):
        if rest.startswith(m):
            return s[:i] + m
    if rest[:2].rstrip(".").isdigit() and rest[1:3] == ". ":
        return s[:i] + rest[:3]
    return s[:i]


def main():
    issues = json.load(open(FC / "issues.json"))
    by_id = {x["id"]: x for x in issues}
    ids = [v[0] for v in V]
    assert len(ids) == len(set(ids)) == 70, (len(ids), len(set(ids)))
    assert set(ids) == set(by_id), set(by_id) ^ set(ids)
    texts = {k: p.read_text() for k, p in FILES.items()}
    for k, p in FILES.items():
        print(k, hashlib.md5(p.read_bytes()).hexdigest())
    print("issues.json", hashlib.md5((FC / "issues.json").read_bytes()).hexdigest())
    out, bad = [], 0
    for vid, verdict, reason, repl in V:
        iss = by_id[vid]
        n = texts[iss["file"]].count(iss["quote"])
        if n != 1:
            bad += 1
            print(f"QUOTE COUNT {vid}: {n}")
        if repl is not None and lead(repl) != lead(iss["quote"]):
            bad += 1
            print(f"LEAD MISMATCH {vid}: {lead(iss['quote'])!r} vs {lead(repl)!r}")
        fr = iss["replacement"]
        if repl is None and fr and not fr.startswith("[INSTRUCTION") and lead(fr) != lead(iss["quote"]):
            bad += 1
            print(f"LEAD MISMATCH (fact-checker) {vid}: {lead(iss['quote'])!r} vs {lead(fr)!r}")
        rec = {"id": vid, "verdict": verdict, "reason": reason}
        if repl is not None:
            rec["corrected_replacement"] = repl
        out.append(rec)
    (FC / "verify" / "verdicts.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    from collections import Counter
    print(Counter(v[1] for v in V))
    print("problems:", bad)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
