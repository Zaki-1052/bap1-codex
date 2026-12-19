# research/reviews/opus_audit/coverage_matrix/gen_coverage.py
"""Write coverage.tsv: one row per claim or panel -> producing run -> audit coverage -> risk -> priority.

Rows are hand-curated from the claim documents and the audit records named in README.md.
Counts quoted in the notes come from logs/scope_checks.log and logs/read_lengths_subsample.log.
Run: /data2/codex/work/environments/astra/bin/python -I gen_coverage.py
"""
import csv
import sys
from pathlib import Path

COLS = ["row_id", "source_doc", "claim_or_panel", "claim_status", "pipeline_id", "producing_code",
        "inputs", "inputs_on_EC2", "audit_type", "audited_by_where", "sibling_unit", "risk",
        "priority", "wave3_unit"]

B = "bap1-paper.md"
M = "Methylation-Paper.md"
H = "research/paper/README.md (Hi-C note)"
F = "research/FINDINGS.md + README.md (Astra)"
O = "research/OPUS_REPORT.md"
DPA = "/data2/rs_256/workdir/DPA"
GWP = "/data/rs_256/genomewide_plots"
VIZ = "repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections"

R = []


def add(*row):
    R.append(list(row))


# ---------------- Upstream CUT&RUN / ATAC processing (feeds every chromatin panel) ----------------
add("UP1", B + " Methods", "CUT&RUN trimming, Bowtie2 alignment, pair filter, duplicates kept", "stands (Methods text)", "cutrun_upstream",
    "/data2/rs_256/workdir/integrated.sh; aligned.aug10/integrated.step2.sh", "public FASTQs; lab BAMs (adult H2AK119ub/H3K27ac/H3K27me3/H3K4me3 BAMs absent on EC2; RING1B, P12 H2AK119ub, MeCP2-GST, H2A.Z BAMs present)",
    "partial", "independently re-measured (own alignment) for H2AK119ub/H3K27ac/H3K27me3/H3K27me1/RING1B; logic-only for lab settings",
    "Astra masking (42.5% autosomal N in lab index), fragments; Opus fragment parquets (MAPQ>=30, dedup)", "upstream (Opus inputs only)",
    "No MAPQ filter for peaks/tracks (MAPQ<10 in 5.5-10.8% of sampled reads); fragments >500 bp absent (bowtie2 default -X 500 with -f 3); duplicates kept; reads not trimmed to the configured length 42 (lengths 100-151)",
    "medium", "W3-09")
add("UP2", B + " Methods", "SEACR stringent peak calls defining every histone peak universe (Figs 1-4, S1-S7; Hi-C 1C/2E; Astra full-peak sets)", "stands (Methods text)", "seacr_peaks",
    "aligned.aug10/integrated.step2.sh lines 95/129 (<120 bp fragments) and 166/200 (all fragments); ap_integrated.step2.seacronly.sh",
    "*_treat.stringent.sort_subtracted.bed under Func_annotation_v2/subtracted_bedfiles and blklist_subtract/subtracted_bedfiles", "partial (subtracted peaks yes; source peak files and folder of origin no)",
    "none", "none", "none", "Both fragment classes write identically named SEACR files; the copies used by DiffBind do not record which class; a <120 bp (TF-mode) universe for histone marks would bias peak universes toward accessible sites", "high", "W3-01")
add("UP3", B + " Methods", "Blacklist subtraction and consensus construction (Methods: multiinter >=2 per condition, >=150 bp, union)", "stands (Methods text)", "seacr_peaks",
    "blklist_subtract/subtract_blacklist.sh (bedtools subtract); DiffBind dba.count default minOverlap=2 or peaklist scripts", "250123blacklist.bed; subtracted peak files", "yes",
    "logic-only", "Opus lab_trace (DiffBind defaults, inferred version 3.16); Astra full-peak geometry", "none",
    "Scripts build the consensus inside DiffBind (minOverlap=2 across all samples) not as Methods describe; bedtools subtract splits peaks", "medium", "W3-02")
add("UP4", B + " Methods", "DiffBind configuration and run identity (version, summits, minMembers, normalization, sample sheet)", "stands (Methods text)", "diffbind_main",
    f"{DPA}/diffbind.R, diffbind_summits_false.R, ap_ml_diffbind*.R", f"{DPA}/samplesheets/*.csv; fin_forfigures/*; original/*", "yes (tables, sheets); BAMs mostly no",
    "logic-only", "Opus lab_trace section 4 (defaults; 401 bp outputs imply summit recentering; sheet not recorded)", "none",
    "Three candidate adult H2AK119ub runs give 7,203 / 11,700 / 7,414 FDR<0.05 calls; text numbers mix versions (see 1C, 3A/3B rows)", "high", "W3-02")
add("UP5", B + " Methods", "Percentile normalization (99th percentile of 50 bp bins; '<10%' factors)", "corrected (Opus)", "lab_percentile",
    "media_normalization/backup_backupnormalization.r", f"{GWP}/*.bw", "yes", "re-measured", "Opus lab_trace, red team, verify; three recomputations", "offset_marks (other marks)",
    "Already quantified: mutant offsets H2AK119ub -0.28, H3K27ac +0.16, H3K27me3 +0.24", "done", "")
add("UP6", B + " Methods", "Methods defence: loci that lost H2Aub also lost Ring1B (S2C); scaling cannot create concordant changes", "open", "lab_percentile",
    "Methods text", "RING1B *_norm_rnorm.bw", "yes", "logic-only", "Opus red team (blot argument withdrawn); settle_ctrl3 (two RING1B 'mutants' not deleted)", "ring1b_propagation; offset_marks",
    "Argument rests on S2C, whose RING1B contrast includes two undeleted 'mutants'", "high (owned by sibling)", "")

# ---------------- BAP1 paper Figure 1 and S1/S2 ----------------
add("B1A", B, "1A, S1A rotarod (4-7 months)", "stands", "behavior", "not on EC2", "none", "no", "none", "none", "none", "No computational inputs to audit", "low", "")
add("BS1B", B, "S1B PR-DUB transcripts expressed (TPM)", "stands", "rnaseq_deseq2", "/data2/rs_256/rnaseq", "nuclear RNA", "yes", "input-only", "Astra rna REPORT used same samples", "none", "Low risk", "low", "")
add("BS1C", B, "S1C total H2Aub unchanged on immunoblot", "open", "immunoblot", "none", "single unquantified blot", "no", "logic-only", "Opus red team (cannot choose a scale)", "none", "Cannot be audited further without lab quantification", "low", "")
add("BS1D", B, "S1D PCA H2Aub early and adult", "stands", "diffbind_main", f"{DPA}/diffbind.R dba.plotPCA", "DiffBind objects not saved", "no", "none", "none", "none", "Run identity unknown", "low", "W3-02")
add("B1B", B, "1B, S1E P12 H2Aub DiffBind (4 v 4): few changes", "stands", "diffbind_main", f"{DPA}/diffbind*.R", f"{DPA}/samplesheets/P12_K119ubsamples_instance.csv (BAMs present)", "yes",
    "none (calls); re-measured direction at elements (Opus O2)", "Opus temporal_order", "genotype_sweep_chromatin", "Run identity; power at n=4", "medium", "W3-02")
add("B1C", B, "1C, S1F adult H2Aub DiffBind (6 v 6); '12% of regions' reduced", "stands", "diffbind_main", f"{DPA}/diffbind_summits_false.R (full peaks) or diffbind.R (401 bp)",
    "fin_forfigures/H2AK119ub_adult_BAP1_v2|v3, original/, early-modality/data/PI/adult/K119ub_fullpeak_*.bed", "yes (tables); BAMs no",
    "numbers reproduced (12%) + logic", "this unit: 5,086/41,354 = 12.3% matches full-peak calls; Opus O1 (direction on both scales); Astra masking/ubiquitin; reviews/final/coordinates", "genotype_sweep_chromatin (Ctrl3)",
    "Figure volcano run unknown (401 bp runs give 13.9% or 16.9% of calls, 4.0%/3.8% of rows); n quoted 6 v 6 but sheets contain P51-P68 and P56 animals ('3 months')", "medium", "W3-02")
add("B1D", B, "1D, 2D, 3C, S3D, S6D ChIPseeker annotation; 'promoters more commonly depleted of H2Aub'", "stands", "chipseeker",
    f"{DPA}/ap_ml_diffbind.R (summits=200 windows matched with select='first'); /data2/rs_256/workdir/Func_annotation*", "401 bp summit windows; TxDb knownGene", "yes",
    "none", "none", "none", "Annotation of 401 bp summits rather than full peaks; one-to-many summit matching; ChIPseeker priority and ±3 kb promoter default", "medium", "W3-10")
add("B1E", B, "1E/1F, 2E/2F, S3E/S3F, S6E/S6F Cistrome GIGGLE similarity", "stands", "giggle_web", "Cistrome DB toolkit (web)", "significant peak lists", "no (external index)",
    "none", "none", "none", "No background control; scores scale with region number and width; not reproducible locally", "low", "")
add("BS1G", B, "S1G permutation: developmental vs Bap1 H2Aub changes", "corrected", "regioneR_perm", "lab overlap runs", "/data2/rs_256/workdir/overlap/runs", "yes", "replayed + re-measured",
    "reviews/histone_overlap; reviews/final/histone", "none", "Done", "done", "")
add("B1G", B, "1G/1J/1M limma-edgeR volcanoes of normalized H2Aub in H3K27ac peaks, H3K27me3 peaks, protein-coding genes", "open", "limma_normalized",
    "code only in Slack (#genomics-cut-run 2024-11-05); not on disk", "percentile tracks; region sets probably 220310index29/25 and UCSC protein-coding genes", "partial",
    "re-measured (reimplementation)", "Opus lab_trace section 5", "offset_consumers; provenance", "Offset-sensitive (lab scale lowers every mutant library ~17%)", "high (owned by sibling)", "")
add("B1H", B, "1H/1I/1K/1L/1N deepTools heatmaps of normalized H2Aub (H3K27ac/H3K27me3 summits, ChromHMM states, metagene)", "open", "deeptools_heatmaps",
    f"{GWP}/*/matrix_*.gz (computeMatrix, missing data as zero, 10 bp bins, ±5 kb)", "percentile tracks (Jan 11 2026 versions; the corrupt Ctrl5-ab.bw was not used)", "yes",
    "logic-only (provenance)", "Opus provenance of matrices", "offset_consumers", "Offset-sensitive; aggregate means dominated by strongest sites", "high (owned by sibling)", "")
add("B1O", B, "1O and other locus browser panels (Anxa2r1, Mctp1, Rims1, Lsamp, Zbtb20, Myc, Syt1, Iqsec3, Rph3al)", "stands", "lab_percentile", "pub_browser.R; IGV", "percentile tracks", "yes",
    "none", "none", "offset_consumers", "Scale offset visible as a whole-track shift; selected loci", "low", "")
add("BS2A", B, "S2A/S2B Hox and loci: H2Aub depletion with reduced Ring1B (fixed CUT&RUN)", "open", "ring1b",
    "Ring1B_instance*.csv; RING1B *_norm_rnorm.bw", "4 pairs (3 on 260810, 1 on 260430)", "yes", "re-measured (shares)", "Opus other_assays (Hox RING1B -0.66 raw, -0.34 after scaling)", "ring1b_propagation; offset_marks",
    "Two 260810 'mutants' show no Bap1 deletion (settle_ctrl3)", "high (owned by sibling)", "")
add("BS2C", B, "S2C/S2E Ring1B aggregate: reduced at H2Aub-down sites, subtle gain at H2Aub-up sites", "open", "ring1b",
    f"{DPA}/fin_forfigures/260929_adult_Ring1B (4 pairs) and _3rep (3 pairs)", "RING1B BAMs and tracks", "yes", "re-measured (shares)", "Opus other_assays (+0.40 at gained sites after scaling)", "ring1b_propagation",
    "4-pair run: 154 FDR<0.05 (112 up/42 down); 3-pair run: 1,850 (789/1,061); Astra used the 3-pair run, which contains two undeleted 'mutants'", "high (owned by sibling)", "")

# ---------------- Figure 2 / S3 ----------------
add("B2A", B, "2A/2B, S3B/S3C H3K27ac DiffBind P12 (4 v 4) and adult (5 v 5): more lost than gained", "stands", "diffbind_main", f"{DPA}/diffbind*.R",
    "K27acsamples_instance.csv (5 v 5), P12 sheets; fin_forfigures/H3K27ac_adult_BAP1; early-modality fullpeak K27ac", "yes (tables); BAMs no", "numbers checked (direction only)",
    "this unit: adult 401 bp 5,408 down/3,328 up; full 6,706/5,076; P12 full 5,013/1,703", "genotype_sweep_chromatin", "Text holds in every version checked; run identity still unknown", "low", "W3-02")
add("BS3A", B, "S3A PCA H3K27ac", "stands", "diffbind_main", "dba.plotPCA", "none saved", "no", "none", "none", "none", "Low", "low", "")
add("B2C", B, "2C H3K27ac aggregate at ChromHMM active enhancers: generally reduced", "stands", "deeptools_heatmaps", f"{GWP}/addison_h3k27ac_state12_activeenhancer etc.",
    "percentile H3K27ac tracks; 251230 Challana EmissionState BEDs", "yes", "logic-only", "Opus offsets (H3K27ac mutant +0.16 makes the reduction conservative)", "offset_consumers",
    "ChromHMM state provenance unaudited", "low", "W3-14")
add("B2H", B, "2H log2-log2 H3K27ac vs H2Aub ratios in control H3K27ac peaks: strong inverse relationship", "stands", "limma_normalized", "not on disk", "percentile tracks; control H3K27ac SEACR peaks", "partial",
    "re-measured (related)", "Opus O2 temporal_order (depth scale, held-out dates: ub gain and ac loss scale together)", "offset_consumers",
    "Correlation is offset-invariant; independent animals per mark, so no shared-noise artifact", "low", "")
add("B2I", B, "2G/2I loci; H2A.Z and H2A.Zac decrease at the same enhancers", "stands", "h2az", "H2Az*/H2AZac* sheets; tracks", "H2A.Z BAMs present", "yes",
    "logic-only", "Astra variant (library identities; H2A.Zac run imbalance by genotype); reviews/final/histone placements (old overlap tests retired)", "genotype_sweep_chromatin", "Locus examples only", "low", "")

# ---------------- Figure 3 / S4 / S5 ----------------
add("B3A", B, "3A/3B, S4B/S4C H3K27me3 DiffBind: 'slightly more down than up at both ages'", "stands", "diffbind_main", f"{DPA}/diffbind*.R",
    "K27me3samples_instance.csv (4 v 4), P12 sheets; fin_forfigures/H3K27me3_adult_BAP1; early-modality fullpeak K27me3", "yes (tables); BAMs no", "numbers checked",
    "this unit: adult 401 bp 1,563 down/1,373 up (slightly); full peaks 4,810/2,293 and P12 full 7,144/3,192 (about twofold); Astra contacts audit (Fold sign)", "genotype_sweep_chromatin",
    "Wording fits the 401 bp run, while the '12%' H2Aub figure fits the full-peak run: text mixes versions", "medium", "W3-02")
add("B3F", B, "3F log2-log2 H3K27me3 vs H2Aub in H3K27me3 peaks: most points bottom-left (both lost)", "open", "limma_normalized", "not on disk", "percentile tracks; late H3K27me3 peaks", "partial",
    "none", "none", "offset_consumers (confirm)", "Quadrant placement is offset-sensitive: Opus lab-scale H3K27me3 at its domains is about -0.04 (depth -0.25), H2Aub -0.44 (depth -0.16)", "high (owned by sibling)", "")
add("B3G", B, "3G H3K27me3 vs H3K27me1 ratios in protein-coding genes: weak anticorrelation", "stands", "limma_normalized", "not on disk", "percentile tracks; 20,519 RefSeq unions", "partial",
    "logic-only", "reviews/merged_genes (gene unit); Astra polycomb normal/me1 studies", "none", "Correlation offset-invariant; me1 from other animals", "low", "")
add("BS5", B, "S5A-D H3K27me1 DiffBind in 20,519 genes (344 down, 458 up); S5D example genes", "corrected", "diffbind_genes", f"{DPA}/K27me1_genebodies", "K27me1 sheet (files not on EC2)", "partial",
    "re-measured + logic", "reviews/merged_genes; investigations/polycomb/manuscript.md", "none", "Done", "done", "")
add("B3D", B, "3D/3E, 4A/4B Lsamp/Zbtb20 loci and TPM", "stands", "rnaseq_deseq2", "RNA workbook; tracks", "yes", "yes", "replayed (RNA)", "reviews/final/rna; investigations/rna", "none", "RNA side done; chromatin side locus-only", "low", "")

# ---------------- Figure 4 / S6 / S7 ----------------
add("B4C", B, "4C, S7A/S7B H3K27me3 DiffBind within control H3K27ac peaks: many more increases", "stands", "diffbind_crossmark",
    f"{DPA}/in_K27ac/K27me3_inK27ac_Bap1_adult; diffbind_peaklist*.R", "control H3K27ac peaks; H3K27me3 BAMs (absent)", "partial", "none",
    "Opus depth-scale shares agree in direction (+0.64 at active sites)", "none", "Low counts of one mark in the other mark's peaks; peaklist script variants differ (summits, minMembers, filter=0)", "medium", "W3-06")
add("B4D", B, "4D/4E/4F H3K27me3 aggregates at H3K27ac summits, ChromHMM enhancers, promoters: overall increase", "stands", "deeptools_heatmaps", f"{GWP} matrices", "percentile H3K27me3 tracks", "yes",
    "logic-only", "Opus offsets (lab +0.836 vs depth +0.622 at active sites; direction holds)", "offset_consumers", "Magnitude inflated by +0.24 offset", "low", "")
add("B4H", B, "4H, S7C/S7D H3K27ac DiffBind within control H3K27me3 peaks: overall increase", "stands", "diffbind_crossmark",
    f"{DPA}/in_K27me3/K27ac_inK27me3_Bap1_adult", "control H3K27me3 peaks; H3K27ac BAMs (absent)", "partial", "none",
    "Opus depth: H3K27ac at H3K27me3-only domains +0.35", "none", "As 4C", "medium", "W3-06")
add("B4I", B, "4I/4J H3K27ac aggregates at H3K27me3 summits and bivalent promoters", "stands", "deeptools_heatmaps", f"{GWP} matrices", "percentile H3K27ac tracks", "yes",
    "logic-only", "Opus offsets (lab +0.505 vs depth +0.350)", "offset_consumers", "Direction holds", "low", "")
add("B4K", B, "4K/4L aggregates of H3K27ac, H3K27me3, H2Aub at ATAC-up and ATAC-down sites; 'no overall H2Aub difference at ATAC-up'", "open", "deeptools_heatmaps",
    f"{GWP}/a_bullard_ATAC_*, heatmap_outputs/matrix_bullardaddis_*h2ak119ub_atac_*", "percentile tracks; ATAC_up/ATAC_down.bed", "yes", "none", "none", "offset_consumers (confirm)",
    "A null H2Aub difference on a scale that lowers mutants by 0.28 can hide a depth-scale gain", "high (owned by sibling)", "")
add("B4M", B, "4M permutation of ATAC and histone changes", "corrected", "regioneR_perm", "lab overlap runs", "overlap/runs", "yes", "replayed + re-measured", "reviews/histone_overlap", "none", "Done", "done", "")
add("BS6B", B, "S6A-C ATAC DiffBind (6 v 6, MACS2 narrow): >13,000 of >75,000; 12% up, 6% down", "stands", "atac",
    "/data/rs_256/workdir/integrated_atac.sh (CUT&RUN aligner, no Tn5 shift); DiffBind ATAC_instance.csv", "fin_forfigures/ATAC_adult_Bap1_all holds plots only; peaks yes; BAMs no", "partial",
    "input-only", "Astra used ATAC calls (spatial, specificity); Astra found genotype-linked pUC19/vector reads in all mutant ATAC libraries", "genotype_sweep_chromatin",
    "Counts not reproduced; ATAC-specific processing (Tn5 offset, mitochondrial reads, fragment class for MACS2) unaudited", "medium", "W3-07")
add("BS6G", B, "S6G/S6I ATAC within H3K27ac and H3K27me3 peaks (DiffBind)", "stands", "diffbind_crossmark", f"{DPA}/in_K27ac/ATAC_inK27ac_Bap1, in_K27me3/ATAC_inK27me3_Bap1",
    "peaks; ATAC BAMs absent", "partial", "none", "none", "none", "As 4C", "medium", "W3-06")
add("BS6H", B, "S6H/S6J Rph3al and heterochromatic loci", "stands", "lab_percentile", "browser", "tracks", "yes", "none", "none", "none", "Locus examples", "low", "")

# ---------------- Figure 5 / S8 ----------------
add("B5A", B, "5A-5C, S8 RNA PCA, DE counts by age (DESeq2, q<0.05, FC>1.5)", "corrected", "rnaseq_deseq2", "lab DESeq2; workbooks in repos/mariner_hi-c/tads", "nuclear RNA counts", "yes",
    "replayed + re-measured", "reviews/final/rna; investigations/rna; reviews/rna", "genotype_sweep_dna_hic_rna", "Done (progression depends on metric)", "done", "")
add("B5H", B, "5H/5I histone ratios (mutant/control) within up- and down-regulated genes, adult and P12", "open", "limma_normalized",
    "not located (candidates: 260417_rna_*_promoter2kb.bed with apQuant*.sh)", "percentile tracks; DE gene lists", "partial", "none", "none", "offset_consumers (confirm)",
    "Every mark carries a genotype offset on the lab scale; 'less H2Aub' and 'gained H3K27me3' are the directions the offsets produce in all genes", "high (owned by sibling)", "")
add("B5J", B, "5J GO of adult DE genes", "stands", "go", "unknown (Methods: GO analysis)", "DE lists", "yes", "none", "none", "none", "Background choice unknown", "low", "")
add("B6", B, "Figures 6-7 forebrain behavior, EEG, electrophysiology (Emx1-Cre)", "stands", "forebrain", "not on EC2", "none", "no", "none", "none", "none", "No computational inputs", "low", "")

# ---------------- Methylation paper ----------------
add("M1", M, "R1 MeCP2-GST: thousands of differential sites in adults, none in young neurons; PCA clusters only in adults", "open", "mecp2_diffbind",
    f"{DPA}/MeCP2/* (diffbind scripts); MACS2 broad peaks", "MeCP2_P12_DiffBind_260528.csv (2 v 2), MeCP2_DiffBind_P12and13_260608.csv (7 v 7), MeCP2_adult_Fall2025.csv (7 v 7, two runs)", "yes (BAMs and peaks)",
    "none", "none", "gst_scale (only section 75)", "P12 2 v 2: 164,974 sites, 0 FDR<0.05; P13 5 v 5: 93,156, 0; adult 7 v 7 'filtered_final': 36,804, 8,248. Different n, consensus size and filtering; adult pools two runs without a batch term",
    "high", "W3-03")
add("M1b", M, "R1 adult MeCP2-GST run identity (volcano and all downstream lab analyses)", "open", "mecp2_diffbind",
    "repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt (Feb 2026) vs DPA/MeCP2/260806_MeCP2_adult_filtered_final (Aug 2026)", "both tables", "yes", "input-only",
    "Astra reviews/gst used the Feb table (8,712 autosomal calls)", "gst_scale", "Feb: 202,650 rows, 8,886 calls (7,686 up/1,200 down); Aug: 36,804 rows, 8,248 calls (6,483/1,765)", "medium", "W3-08")
add("M1c", M, "R1 aging contrasts (adult vs young in ctrl and mut); 'seems to bind active promoters mostly'", "open", "mecp2_diffbind", f"{DPA}/MeCP2/MeCP2_ctrl_adultvsyoung, _mut_adultvsyoung", "tables", "yes",
    "logic-only", "reviews/audit_methylation section 77 (conditional on selected sets)", "none", "Age contrasts confound age with sequencing run (ctrl 13,752 calls; mut 33,763)", "medium", "W3-08")
add("M2", M, "R2 relocation of GST-MeCP2 at neuronal genes (sections 83, 86)", "corrected", "biomodal_viz", f"{VIZ}/section_83, 86", "lab tables", "yes", "replayed + logic", "reviews/audit_methylation", "gst_scale", "Done", "done", "")
add("M3", M, "R3 GST-MeCP2 reads chromatin state (sections 59, 60, 62, 67, 74, 11)", "corrected", "biomodal_viz", f"{VIZ}/section_11, 59, 60, 62, 67, 74", "lab tables", "yes",
    "replayed + logic", "reviews/audit_methylation; reviews/gst; reviews/final/gst.md (OR 5.16 retired)", "gst_scale", "Done", "done", "")
add("M3b", M, "R3 5mC up and 5hmC down at the same loci", "stands", "evoc_modality", "Astra dyads", "evoC counts", "yes", "re-measured", "investigations/dyads; reviews/dyads", "none", "Done", "done", "")
add("M4", M, "R4 most 5mC/5hmC DMRs in gene bodies, CpG shores and shelves (DMR heatmap per context)", "open", "evoc_modality",
    f"{VIZ}/section_03_dmr_statistics.R, section_08_enrichment.R; modality custom-region outputs (run-5)", "modality/outputs/run-5/outputs_CG/Results/*", "yes",
    "none", "none (assay_model covers the binomial variance model, not the context distribution)", "none", "Counts per context scale with feature number, CpG number and coverage; fixed binomial model over-calls (investigations/assay_model)", "high", "W3-04")
add("M4b", M, "R4 sex differences for 5mC and 5hmC (PCA)", "open", "evoc_modality", f"{VIZ}/section_85_qc_pca_sex.R; early-modality section_85b_bioqc_pca.R", "per-pool methylation", "yes",
    "none", "none", "none", "One pool of three mice per sex x genotype x batch; sex crossed with batch (verified in metadata.tsv) but n=2 pools per sex per genotype", "medium", "W3-04")
add("M5", M, "R5 gene-body 5mC increase / 5hmC decrease counts, volcano, quadrants", "corrected", "evoc_modality", f"{VIZ}/section_04, 05; early-modality section_102",
    "run-5 DMR tables; quant_CG_adult", "yes", "replayed + re-measured", "investigations/counts, assay_model; reviews/final/coordinates", "none", "Done (model-sensitive frequencies)", "done", "")
add("M5b", M, "R5 effect-size plot and asymmetric-direction bar plot", "open", "evoc_modality", f"{VIZ}/section_05_coordinated_changes.R, section_07_effect_size.R", "DMR tables", "yes",
    "logic-only", "investigations/counts (full distributions)", "none", "Plots restricted to significant DMRs create apparent depletion near zero (selection)", "medium", "W3-05")
add("M5c", M, "R5 active promoters increasingly methylated, repressed promoters losing methylation (methylation vs chromatin state)", "open", "evoc_modality",
    f"{VIZ}/section_10_chromatin_state.R, section_68-70", "ChromHMM/peak overlaps; promoter DMRs", "yes", "none", "none", "none",
    "Chromatin-state labels, promoter definition, denominators and significance-only populations unchecked", "medium", "W3-05")
add("M5d", M, "R5 MeCP2-down sites specific to Polycomb targets (heatmap)", "open", "biomodal_viz", f"{VIZ}/section_63_mecp2_master_heatmap.R, section_30_polycomb_target_enrichment.R", "section 11 master table", "yes",
    "logic-only (input defect)", "reviews/audit_methylation impact (section 63 consumes the defective section 11 master)", "gst_scale", "Specificity claim itself never tested against a background", "medium", "W3-05")
add("M6", M, "R6 Tet expression decreased in adult", "retired", "rnaseq_deseq2", "early-modality section_94_tet_slc_expression.R", "adult workbook", "yes", "replayed", "investigations/rna REPORT", "none", "Retired", "done", "")

# ---------------- Hi-C note and paper ----------------
add("H1", H, "1C, 2E, S1F overlap panels; 2C/2D/2F; 4G direction; loop selection; ABC steps", "corrected", "hic_paper", "/data2/rs_256/hic/cool/paper/*", "staged CSVs, coolers", "yes",
    "replayed + re-measured", "reviews/audit_contacts, paper_versions, paper_null_critique, paper_supplement, final", "none", "Done", "done", "")
add("H2", H, "Hi-C paper panels outside the note (1B switches, Figs 3-7, S2-S9)", "open", "hic_paper", "/data2/rs_256/hic/cool/paper/Figure3-7, Supplementary", "coolers, staged results", "yes",
    "logic-only (lab)", "lab METHODS_AUDIT_2026-12-19.md (4G, 5C, 5E/F, 6D, 6E/F, 7C, S4 found and partly fixed)", "none",
    "Lab audit did not check S3, S5-S9 pileups, FitHiC2 trans, mapping/QC; no independent replay", "low", "W3-15")
add("H3", H, "Hi-C upstream: Juicer maps, HiCCUPS calls, HOMER PC1 orientation", "stands", "hic_upstream", "nf-core / Juicer runs (configs not in tree)", "12 .hic maps; HOMER PC1", "yes",
    "re-measured (raw window sums)", "reviews/audit_contacts/loops (461,442 sums); Astra contacts (oriented PC1)", "none", "Mapping/QC unaudited", "low", "W3-15")

# ---------------- Astra headline and secondary claims ----------------
add("A1", F, "Matched DNA groups (31%->64%; mutants 55% vs 69%); KR minus Ac separation", "stands (qualified)", "astra_regulatory_dna", "investigations/regulatory_dna, acquisition", "evoC/EM counts; chromatin fragments", "yes",
    "replayed + re-measured", "reviews/match_audit, final/dna, audit_primary, integrated; verification/", "genotype_sweep_chromatin; ring1b_propagation",
    "KR screen uses H3K4me3 and RING1B libraries; two of three 260810 RING1B 'mutants' undeleted; H3K4me3 sheet versions differ (5+5 with a 240927 pair vs 4+3)", "medium", "W3-11")
add("A2", F, "Strand-gap attenuation in two chemistries", "stands (qualified)", "astra_strands", "investigations/em_strands, evoc_strands", "EM and evoC strand exports", "yes",
    "replayed + re-measured", "reviews/audit_primary, em_alternatives, evoc_chemistry, age_transfer, strand_audit", "none", "Vendor evoC calling and strand export not auditable", "low", "")
add("A3", F, "RING1B distinguishes exceptions; early-only low regions (57.7% of net decrease)", "stands (qualified)", "astra_ring", "investigations/ring_dna, valleys", "lab RING1B 3-pair DiffBind; evoC", "yes",
    "re-measured (labels and means)", "reviews/ring_dna (labels, group means)", "ring1b_propagation", "Depends on the 3-pair RING1B calls", "high (owned by sibling)", "")
add("A4", F, "Development timing: Frank/Zhao/Sarropoulos groups, lineage, split ATAC, nuclear trans contacts", "stands (exploratory)", "astra_development",
    "investigations/development, lineage, specificity, nuclear", "public references; lab fragments and evoC", "yes", "internal second implementations only",
    "consultations (reviews/design, alternatives); reviews/opus_redteam reused lineage", "none", "No external numerical audit of the group definitions or ratio-of-means vs mean-of-logs choices", "medium", "W3-13")
add("A5", F, "Histones and RNA: four-group H3K27me1/H3K36me2 DNA, inside genes, new H3K27me3 peaks", "stands (exploratory)", "astra_polycomb",
    "investigations/four_dna, inside_genes, polycomb", "lab chromatin, H3K36 libraries, evoC, RNA", "yes", "internal second implementations only",
    "reviews/merged_genes; polycomb closeout (444 commands)", "none", "four_dna and inside_genes never reviewed outside Astra's own checks", "medium", "W3-12")
add("A6", F, "Long genes and external perturbations (Brd4/Etv1), local RNA, cerebellar Dnmt3a, NSD1", "stands (exploratory)", "astra_rna_ext",
    "investigations/long_genes, perturbation_rna, local_rna, cerebellar_dnmt, nsd_check", "public data; lab RNA", "yes", "internal second implementations only",
    "reviews/long_genes (consultation) for long_genes only", "none", "perturbation_rna, local_rna, cerebellar_dnmt, nsd_check have no outside review", "low", "W3-12")
add("A7", F, "GST and non-CG: modified CAC rises at 949/972 GST gains; pUC19 vector reads", "stands", "astra_noncg", "investigations/noncg, assay_qc; emseq-repo/scripts/03_mch_differential.R (replayed)", "EM-seq", "yes",
    "replayed + re-measured", "reviews/gst; investigations/noncg technical", "gst_scale", "Done", "done", "")
add("A8", F, "RNA cohorts, Eomes, Tet, Dnmt1", "stands", "astra_rna", "investigations/rna, cell_identity", "RNA", "yes", "replayed + re-measured", "reviews/rna, cell_identity", "genotype_sweep_dna_hic_rna", "Done", "done", "")

# ---------------- Opus report ----------------
add("O1", O, "Finding 1 percentile offsets (-0.28, +0.16, +0.24)", "stands", "opus_ub", "investigations/ub_composition/lab_trace, code", "tracks, fragments", "yes", "re-measured x3",
    "red team, verify, factcheck", "rederive_offsets_background; offset_marks", "In progress", "done (sibling)", "")
add("O2", O, "Finding 2 active-element gain by H3K27ac decile; P12 fractions 46%/33%", "stands", "opus_temporal", "investigations/temporal_order/code/temporal.py, summit_profiles.py", "fragments", "yes",
    "logic-only (red team claim 2)", "reviews/opus_redteam; opus_freshread", "code_main", "P12 fractions single implementation", "medium (owned by sibling)", "")
add("O3", O, "Finding 3 H3K27me3 +1.14 vs +0.48; domain share; Hox; RING1B +0.40", "stands", "opus_other_assays", "investigations/ub_composition/other_assays", "realigned H3K27me3, RING1B", "yes",
    "re-measured (partly)", "factcheck; me3 selection check", "me3_matching; rederive_me3_compartment; ring1b_propagation; code_delegates", "RING1B pairs include undeleted mutants", "high (owned by sibling)", "")
add("O4", O, "Finding 4 megabase map; Finding 5 E. coli spike", "stands", "opus_ub", "ub_composition code, spike", "fragments", "yes", "re-measured (verify, sensitivity)", "red team; verify", "code_main; code_delegates; upstream", "In progress", "done (sibling)", "")

# ---------------- Other repos ----------------
add("X1", "repos/early-modality timecourse + P12 sections", "P12 genotype sections, timecourse 'Control only' 5hmC-rise class, B-compartment escapers (113 peaks), CpG islands", "not in listed claims", "early_modality",
    "early-modality/viz_sections (95, 96, 97, 99, 101), timecourse/scripts (90-99)", "P12 and timecourse modality outputs", "yes", "partial", "investigations/progression, reviews/stage (cross-age directions); assay_model (P12 genes)", "none",
    "Significance-based classes in one genotype treated as absent in the other", "low", "")
add("X2", "repos/mariner_hi-c biomodal H3K36 sections 38-41; DPA/H3K36me2", "H3K36me2/me3 and DNMT3A vs DNMT3B discrimination", "not in listed claims", "biomodal_viz",
    f"{VIZ}/section_38-41; {DPA}/H3K36me2", "H3K36 DiffBind (lab sheet labels S8 as mut4, consistent with Astra's genotype finding)", "partial (BAMs no)", "logic-only", "investigations/polycomb/legacy.md; cohorts (S8 label)", "genotype_sweep_chromatin",
    "Public deposit label of S8 (ctrl4) differs from lab sheet (mut4)", "low", "")
add("X3", "repos/emseq-repo", "mCH gene-body differential, dmrseq, integration Fisher tests", "not in listed claims", "emseq", "emseq-repo/scripts/03_mch_differential.R, mch_dmrseq, 04_mch_integration.R", "EM-seq aggregates", "yes",
    "replayed (differential) + logic", "investigations/noncg technical (lambda and edgeR-version sensitivity); reviews/audit_methylation emseq_handoff_audit", "none", "Integration Fisher tests not replayed; no current claim depends", "low", "")
add("X4", "deepTools / ChromHMM inputs", "ChromHMM emission states (251230 EmissionState BEDs) used in 1I, 1L, 2C, 4E, 4F, 4J and Hi-C anchor classes", "stands", "chromhmm",
    f"{GWP}/251230-Challana-EmissionState*.bed", "state BEDs; model not on EC2?", "partial", "none", "none", "none", "State calling (marks, samples, number of states, which age) undocumented in the record", "medium", "W3-14")
add("X5", "track identity", "H2AK119ubCtrl5-ab.bw is a truncated, unreadable copy (62 MB vs 114 MB); Ctrl5ab.bw (no hyphen) is identical to Ctrl5.bw", "note", "lab_percentile", GWP, "tracks", "yes",
    "re-measured", "this unit (scope_checks.log)", "provenance", "Heatmap matrices checked here used the Jan 11 Ctrl5 track; no effect found", "low", "")


# ---------------- Revisions after the advisor review (19:20-19:30 UTC) ----------------
# Field overrides by row id; evidence in logs/scope_checks_2.log, logs/seacr_class_test.log,
# logs/read_lengths_subsample.log. S2 status taken from reviews/opus_audit/README.md read at 19:24 UTC.
S2 = "reported by settle_ctrl3 (checked by primary Opus; wave-2 verifier still pending at 19:24 UTC)"
REVISE = {
    "UP1": {"risk": "No MAPQ filter before peak calling (MAPQ<10 in 5.5%, 5.8%, 10.8% of sampled reads); no fragments >500 bp (bowtie2 default -X 500 with -f 3); duplicates kept (as Methods state); 71.7%, 48.9%, 38.9% of reads at full length (150-151 or 100-101 bp), the rest shortened by Trimmomatic; kseq_test only trims 6 bp from reads exactly 42 bp long (benign)"},
    "UP2": {"audit_type": "re-measured here for 4 libraries + 3 developmental files",
            "audited_by_where": "this unit: logs/seacr_class_test.log, logs/scope_checks_2.log",
            "risk": "RING1B (2 libraries) and P12 H2AK119ub (2): SEACR max signal equals the all-fragment pileup in 297-300/300 peaks and the <120 bp pileup in 0/300; developmental H2AK119ub peaks equal all-fragment SEACR minus blacklist (3/3 files identical). Adult H2AK119ub/H3K27ac/H3K27me3 files keep SEACR columns but their BAMs are absent: untested",
            "priority": "medium"},
    "UP6": {"risk": "Argument rests on S2C; two 260810 RING1B 'mutants' show no deletion, " + S2},
    "BS2A": {"risk": "Two 260810 'mutants' show no Bap1 deletion, " + S2},
    "BS2C": {"risk": "4-pair run: 154 FDR<0.05 (112 up/42 down); 3-pair run: 1,850 (789/1,061); Astra used the 3-pair run; two of its three mutants undeleted, " + S2},
    "B1B": {"risk": "Run identity; power at n=4. Sheet peak names (230815/241206 runs) differ from BAM names (S39-S46_L001) but SEACR maxima match the BAM pileups exactly"},
    "B1H": {"inputs": "percentile tracks; 127 matrices in both genomewide_plots trees, 17 with H2AK119ub labels, 7 use '-ab' labels with the intact Ctrl5ab copy; none uses the truncated Ctrl5-ab.bw"},
    "M1": {"risk": "P12 run 2 v 2 (summary file): 164,974 sites, 0 FDR<0.05; P13 run 5 v 5 (FILTERED_USED sheet): 93,156, 0; adult 'filtered_final' 7 v 7 = 2 v 2 from run 250724 (P90) + 5 v 5 from run 250917: 36,804, 8,248. Condition-only design inferred from the script family that writes these file names"},
    "M1c": {"risk": "Aging runs compare 8 adult (2 P90 + adult 1-6, including a sixth pair absent from the genotype run) with 7 young (5 P13 + 2 P12) per genotype; age confounded with sequencing run (ctrl 13,752 calls; mut 33,763)"},
    "A1": {"risk": "KR screen uses public H3K4me3 3 v 3 (P50 pair + two P60 per genotype; P68 control for sensitivity only; the 240927 pair is not used) and the RING1B 3+3 panel plus 1+1 pair; two RING1B 'mutants' undeleted, " + S2,
           "priority": "medium (owned by sibling)", "wave3_unit": ""},
    "A3": {"risk": "Depends on the 3-pair RING1B calls; two of three mutants undeleted, " + S2},
    "O3": {"risk": "RING1B pairs include undeleted mutants, " + S2},
    "X1": {"risk": "No unit: no claim in the listed documents uses these sections; the P12 genotype and cross-age numbers FINDINGS uses were re-derived by Astra (assay_model, progression) and checked in reviews/stage"},
}
NEW = [
    ["BS9", B, "Figure S9 (named in the task) is absent from the supplied draft; legends run S1-S8", "absent", "none", "none", "none", "no", "none", "this unit (bap1-paper.md headings)", "none", "Nothing to audit", "low", ""],
    ["A9", F, "Scale and cell states: spatial core/flank, dyads, mixture bounds, state mixtures", "stands (qualified)", "astra_scale", "investigations/spatial, dyads, composition, state_mixture", "evoC counts; external references", "yes",
     "replayed + re-measured", "reviews/dyads (direct.py), mixture_critique, alternatives, integrated", "none", "Covered", "done", ""],
    ["A10", F, "Genome organization: architecture ratios, PC1 and contacts, trans contact preference (-6.42%/-6.62%; +54.47% vs +54.13%)", "stands (exploratory)", "astra_hic",
     "investigations/architecture, contacts, nuclear (contact_effects.py)", "lab 100 kb matrices; Zhao reference maps", "yes", "re-measured (architecture, contacts); input-only (nuclear trans effects)",
     "reviews/architecture/verify.py; reviews/audit_contacts (replays nuclear panels.py/sources.py only)", "none", "Trans-preference effects never recomputed outside Astra", "medium", "W3-11"],
    ["A11", F, "Kinetics: two-step path reduces the 5hmCG overshoot from 4.77 to 0.76 points", "stands (illustrative)", "astra_kinetics", "investigations/kinetics", "evoC", "yes",
     "re-measured", "reviews/acquisition (kinetic paths)", "none", "Covered", "done", ""],
    ["A12", F, "Valleys: early-only RING1B gains (143-145/756; -13.67 points; 57.7% of net decrease)", "stands (qualified)", "astra_ring", "investigations/valleys", "lab RING1B 3-pair calls; evoC", "yes",
     "input-only", "reviews/gu_critique uses its summits for a cortical comparison, not a recomputation", "ring1b_propagation", "Depends on the 3-pair RING1B calls; recompute after ring1b_propagation", "medium", "W3-11"],
    ["A13", F, "Variant and positional asymmetry (H2A.Z family, left-right arm contrasts)", "stands (exploratory)", "astra_variant", "investigations/variant, asymmetry", "H2A.Z BAMs; evoC", "yes",
     "logic-only", "reviews/final (library identities)", "none", "asymmetry numbers never recomputed outside Astra", "low", "W3-12"],
]


def apply_revisions():
    idx = {r[0]: r for r in R}
    for rid, changes in REVISE.items():
        assert rid in idx, rid
        for col, val in changes.items():
            idx[rid][COLS.index(col)] = val
    for row in NEW:
        assert row[0] not in idx, row[0]
        R.append(row)


def main():
    apply_revisions()
    out = Path(__file__).with_name("coverage.tsv")
    ids = [r[0] for r in R]
    assert len(ids) == len(set(ids)), "duplicate row ids"
    for r in R:
        assert len(r) == len(COLS), (r[0], len(r))
        for v in r:
            assert "\t" not in v and "\n" not in v, r[0]
    with out.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        w.writerows(R)
    # read back and assert constant width
    with out.open() as fh:
        widths = {len(line.rstrip("\n").split("\t")) for line in fh}
    assert widths == {len(COLS)}, widths
    pri = {}
    for r in R:
        pri[r[12]] = pri.get(r[12], 0) + 1
    print(f"wrote {out} rows={len(R)} cols={len(COLS)}")
    for k in sorted(pri):
        print(f"TALLY\tpriority={k}\trows={pri[k]}")
    sib = sum(1 for r in R if r[10] not in ("none", "") and r[12] not in ("done",))
    w3rows = sum(1 for r in R if r[13])
    print(f"TALLY\trows_with_a_wave3_unit={w3rows}\trows_without={len(R) - w3rows}\trows_naming_a_sibling_and_not_done={sib}")
    w3 = {}
    for r in R:
        if r[13]:
            w3.setdefault(r[13], []).append(r[0])
    for k in sorted(w3):
        print(f"WAVE3\t{k}\t{','.join(w3[k])}")


if __name__ == "__main__":
    sys.exit(main())
