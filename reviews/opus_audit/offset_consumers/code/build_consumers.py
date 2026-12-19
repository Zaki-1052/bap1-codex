# research/reviews/opus_audit/offset_consumers/code/build_consumers.py
"""Write consumers.tsv: every located reader of lab percentile-normalized chromatin tracks, with the statistic,
the claim it feeds and whether it is sensitive to a genotype-dependent multiplicative offset of mutant tracks.
Each entry names a file and line and a substring that must occur on that line (checked here, fails loudly).
Classes:
  invariant          constant per-library factor cancels exactly (within-library contrast, rank, control-only,
                     or the script re-normalizes mutant to control by a median/size factor)
  near-invariant     cancels except through a pseudocount or a linear (not log) difference that is ranked/correlated
  sensitive          mutant-minus-control level, sign count, threshold call, mean change or absolute comparison
  by-design          the script measures the scale itself (Opus O1 work)
  not-a-consumer     matched the search but reads raw reads, methylation tracks, or no CUT&RUN track
  producer           writes the percentile-scaled tracks
"""
import csv
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]
R = "/data2/codex/research/"; L = "/data2/codex/repos/"; H = "/data2/rs_256/hic/cool/paper/"
BIO = L + "mariner_hi-c/biomodal/downstream/scripts/"
E = [
# ---------------- lab: producer and visualisation ----------------
("lab", L+"mariner_hi-c/lab/pipeline-scripts/media_normalization/backup_backupnormalization.r", 122, "quantile(x,.99)",
 "all percentile-normalized CUT&RUN tracks", "99th percentile of non-zero 50 bp bins equalized across a mark's libraries",
 "Bap1 paper Methods line 499; every downstream use", "producer",
 "Source of the genotype-dependent factor: when the top percentile itself changes with genotype, every mutant library is rescaled by one constant relative to depth.", "offsets_by_mark.tsv"),
("lab", L+"mariner_hi-c/lab/pipeline-scripts/genomewide_plots/heatmaps.sh", 74, "computeMatrix reference-point",
 "/data/rs_256/genomewide_plots H2AK119ub{Ctrl,Mut}1-6 etc.", "deepTools reference-point matrices and heatmaps, ctrl vs mut panels",
 "Bap1 paper Fig 1I/1L-type aggregate heatmaps (ChromHMM states, DiffBind up/down); Opus O1 provenance", "sensitive",
 "Mutant panels are drawn on a scale shifted by the mark offset (H2AK119ub -0.28 log2); relative heights between genotypes change, within-panel shape does not.", "Opus lab_trace class sums (not redone here)"),
("lab", L+"mariner_hi-c/peaks/heatmaps/heatmaps.sh", 74, "computeMatrix reference-point", "lab tracks (passed as -S list)",
 "deepTools heatmaps ctrl vs mut", "manuscript heatmaps (visual)", "sensitive", "Same as genomewide_plots/heatmaps.sh.", ""),
("lab", L+"mariner_hi-c/peaks/heatmaps/apScaleRegions.sh", 75, "computeMatrix scale-regions", "lab tracks", "deepTools scale-regions heatmaps ctrl vs mut",
 "manuscript heatmaps (visual)", "sensitive", "Between-genotype heights shift by the offset.", ""),
("lab", L+"mariner_hi-c/peaks/heatmaps/ap_refpoint_heatmap.sh", 75, "computeMatrix reference-point", "lab tracks", "deepTools heatmaps",
 "manuscript heatmaps (visual)", "sensitive", "Between-genotype heights shift by the offset.", ""),
("lab", L+"mariner_hi-c/peaks/heatmaps/ap_refpoint_heatmap2.sh", 75, "computeMatrix scale-regions", "lab tracks", "deepTools heatmaps",
 "manuscript heatmaps (visual)", "sensitive", "Between-genotype heights shift by the offset.", ""),
("lab", L+"mariner_hi-c/peaks/heatmaps/heatmapjai.sh", 62, "computeMatrix reference-point", "lab tracks", "deepTools heatmaps",
 "methylation-paper heatmaps (visual)", "sensitive", "Between-genotype heights shift by the offset.", ""),
("lab", L+"astra-sources/research/bap1-paper.md", 499, "percentile-based method", "plotted H2AK119ub/H3K27ac/H3K27me3 tracks (6v6, 5v5, 4v4)",
 "edgeR/limma on percentile-normalized region quantitation (Fig 1G/1J/1M/1N volcanoes); notebooks not on EC2",
 "Bap1 paper Figure 1 heterochromatin and gene-body H2AK119ub decreases", "sensitive",
 "Every region logFC shifts by the offset; counts of 'down' regions inflate. Reimplemented by Opus: gene-body median -0.48 lab vs -0.20 depth (87% vs 68% negative).",
 "Opus lab_trace/results/region_limma.tsv, region_stats.tsv"),
# ---------------- lab: methylation project (biomodal) ----------------
("lab", BIO+"preprocess_k119ub_bigwig.R", 179, "scale_factor <- median_ctrl / median_mut", "merged H2AK119ub ctrl/mut (loop-class *_merged.bw)",
 "gene-body/promoter mean signal; mutant rescaled so median non-zero gene body equals control; log2fc", "feeds sections 18, 59, 67a, 87 (k119ub_gene_signal.tsv)", "invariant",
 "The median-ratio rescale absorbs any constant mutant factor. It imposes its own closure (median gene unchanged), distinct from both depth and percentile scales.", ""),
("lab", BIO+"viz_sections/section_18_k119ub_bigwig_signal.R", 120, "wilcox.test(gb_mut_signal, gb_ctrl_signal", "k119ub_gene_signal.tsv (median-rescaled)",
 "paired Wilcoxon, median log2FC per methylation group (k119ub_bigwig_signal_summary.tsv)", "Methylation paper: 5mC-up genes gain K119ub (median log2FC +0.059)", "invariant",
 "Inputs median-rescaled (preprocess_k119ub_bigwig.R:179). 'vs zero' means 'vs the median gene'.", ""),
("lab", BIO+"viz_sections/section_87_mechanism_summary.R", 72, "k119ub_bigwig_signal_summary.tsv", "section 18 summary", "panel A effect size BAP1->K119ub",
 "Methylation paper mechanism figure", "invariant", "Inherits median rescale; the panel cannot show a genome-wide change by construction.", ""),
("lab", BIO+"viz_sections/section_67_mecp2_k119ub_unmethylated.R", 79, "wilcox.test(our_genes$gb_log2fc", "k119ub_gene_signal.tsv",
 "67a: K119ub log2FC in 356 MeCP2-up/no-methylation genes vs rest; Fisher of log2FC>0", "Methylation paper section 67 (Astra flagged 181 archival 5hmC calls in this set)", "invariant",
 "Median-rescaled input; between-group comparison.", ""),
("lab", BIO+"viz_sections/section_67_mecp2_k119ub_unmethylated.R", 268, "mark_log2fcs[[mark_name]] <- log2", "sdsc merged H3K27me3/H3K27ac/ATAC Ctrl/Mut.bw",
 "67b: per-mark gene-body log2(mut/ctrl) at 356 genes, one-sample Wilcoxon vs 0", "Methylation paper: these genes gain K27me3, lose K27ac, gain ATAC", "sensitive",
 "Absolute log ratio vs 0; shift equals -factor of the merged pair. For these files the measured factors (-0.089 K27ac, -0.008 K27me3, +0.036 ATAC, ATAC not rule-scaled) are within the +/-0.10 depth-total noise, so no percentile effect is demonstrable here.", "q3_section67.tsv"),
("lab", BIO+"viz_sections/section_62_multifeature_chromatin_regression.R", 135, "peaks[[fc_col]] <- log2", "sdsc merged histone + MeCP2 tracks",
 "per-peak log2FC (adaptive pseudocount) as predictors/outcome in lm/glmnet", "section 62 R2 comparisons (Astra: omits non-CG)", "near-invariant",
 "A constant shift of a log2FC predictor is absorbed by the intercept; the adaptive pseudocount makes the shift level-dependent near zero.", ""),
("lab", BIO+"viz_sections/section_65_mecp2_methylation_scale.R", 429, "wt <- wilcox.test(ctrl_sig, mut_sig)", "sdsc merged MeCP2Ctrl/Mut.bw (offset -0.211)",
 "MeCP2-GST mean signal at DMRs ctrl vs mut by methylation status, unpaired Wilcoxon", "Methylation paper: MeCP2-GST rises where 5mC rises", "sensitive",
 "Mutant MeCP2-GST track is ~14% low relative to depth; ctrl-vs-mut comparisons at DMRs shift. Not recomputed here; see unit gst_scale.", "defer gst_scale"),
("lab", BIO+"viz_sections/section_55_mecp2_cg_corrected_proxy.R", 184, "tad$resid_a_mut <- tad$mecp2_mut_mean - tad$predicted_a_mut", "sdsc merged MeCP2 + methylation tracks",
 "mutant residual from a control-fit MeCP2~CG model per TAD", "MeCP2 CG-corrected proxy", "sensitive",
 "Mutant residual = f*mut - prediction; a mutant factor shifts every residual by (f-1)*mut. See gst_scale.", "defer gst_scale"),
("lab", BIO+"viz_sections/section_46_genome_browser_loci.R", 393, "result[[paste0(mark_name, \"_ctrl\")]]", "sdsc merged tracks", "browser tracks ctrl vs mut",
 "locus figures (Syt1 etc.)", "sensitive", "Visual track heights between genotypes.", ""),
("lab", BIO+"viz_sections/poster_syt1_crop.R", 195, "import_bigwig(H2AK119UB_BW$ctrl", "sdsc merged H2AK119ub", "browser crop", "poster", "sensitive", "Visual.", ""),
("lab", BIO+"viz_sections/section_56_mecp2_peak_cg_correction.R", 71, "METHYLATION_BIGWIGS$cg_mc_ctrl", "merged CG methylation bigwigs only",
 "CG mC log2FC at MeCP2 peaks", "section 56", "not-a-consumer", "Reads methylation fractions, not CUT&RUN tracks; MeCP2 values are DiffBind Fold.", ""),
# ---------------- lab: early-modality ----------------
("lab", L+"early-modality/viz_sections/section_96_escaper_histone_vs_rna.R", 130, "_delta", "sdsc merged 7 histone/ATAC tracks + MeCP2",
 "delta = mut - ctrl at 113 escaper peaks; Spearman with RNA log2FC; ctrl/mut medians in log", "escaper walkthrough: which marks track expression", "near-invariant",
 "Rank correlations move by <=0.011; per-peak delta signs and means are sensitive (MeCP2 42/113 -> 67/113 positive; H2AK119ub mean -0.79 -> -0.08).", "q4_section96.tsv"),
("lab", L+"early-modality/scripts/k119ub_p12_limma.R", 83, "eBayes(lmFit(log2(norm[tested", "8 P12 H2AK119ub rnorm tracks via preprocess_k119ub_p12_gene_signal.R",
 "per-gene limma (~batch+condition) after median-ratio size factors (line 132)", "section_14p12 'K119ub Gained' P12 genes (1,172 gb up / 124 down)", "invariant",
 "median_ratio_factors() divides each sample by its median gene ratio, absorbing the percentile factor (own closure: median gene unchanged).", ""),
("lab", L+"early-modality/viz_sections/section_100_timepoint_bigwig_profiles.R", 57, "HISTONE_BIGWIGS$k27ac_ctrl", "P12 and adult merged ctrl/mut tracks",
 "metagene profiles by age and genotype", "timepoint profile figures", "sensitive", "Between-genotype profile heights at each age shift by that pair's offset.", ""),
# ---------------- lab: loops / ABC / Hi-C paper ----------------
("lab", L+"mariner_hi-c/abc/scripts/preprocess_k119ub_enhancer_signal.R", 175, "sample_medians <- apply(signal_mat, 2", "numbered H2AK119ub Ctrl1-4/Mut1-4",
 "enhancer K119ub with median-ratio normalization across 8 samples; log2FC", "ABC steps 10/16 K119ub-filtered enhancer sets", "invariant", "Median-ratio across samples absorbs the factor.", ""),
("lab", L+"mariner_hi-c/loops/scripts/preprocess_k119ub_anchor_signal.R", 169, "median_mut  <- median(mut_nonzero)", "merged H2AK119ub ctrl/mut",
 "anchor K119ub log2FC after median rescale", "h2ak119ub_loop_integration", "invariant", "Median rescale.", ""),
("lab", L+"mariner_hi-c/loops/scripts/build_anchor_span_signal.R", 57, "normalize     = \"none\"", "merged K119ub/K27ac/K27me3/K4me3/ATAC (sdsc-equivalent)",
 "anchor and span mean, delta and log2fc per loop (anchor_span_signal.tsv, run with normalize=none per build_signal.log)", "anchor_span_signal.tsv columns *_delta, *_log2fc", "sensitive",
 "No between-condition normalization; deltas/log2fc carry pair offsets (K119ub -0.152, K27ac -0.089). Current Hi-C paper user reads only *_ctrl columns (Fig3).", ""),
("lab", H+"Figure3_polycomb_cis_range/scripts/loop_polycomb_analysis.py", 44, "anchor1_K27me3_ctrl", "anchor_span_signal.tsv control K27me3",
 "control K27me3 at anchors", "Hi-C paper Fig 3", "invariant", "Control columns only.", ""),
("lab", H+"reference/tads/tad_signal.py", 9, "delta (mut - ctrl)", "ref_bigwigs merged K119ub/K27ac/K27me1/K27me3/H2Az/K4me3/RNA/ATAC",
 "summed signal per TAD span/anchor, delta = mut - ctrl", "TAD_signal_modifications.tsv -> fig1_compartment_tad.py", "sensitive", "Linear delta moves by (f-1)*mut.", "q2_hic_tad.tsv"),
("lab", H+"Figure1_domain_remodeling/scripts/fig1_compartment_tad.py", 113, "add(f\"dPC1 vs d{mark} ({scope})\"", "TAD deltas from tad_signal.py",
 "Pearson/Spearman dPC1 (and dIR) vs dK119ub/dK27ac/dK27me3 across 4,709 TADs", "Hi-C paper Fig 1 correlation table f1_correlations.csv (not on disk)", "sensitive",
 "dPC1 vs dK119ub span Pearson -0.129 -> -0.081 after removing the pair offset; sign unchanged; TADs with K119ub gain 1,396 -> 1,885.", "q2_hic_tad.tsv"),
("lab", H+"Figure2_active_cis_loops/scripts/k27ac_contact_scatter.py", 41, "H3K27acCtrl.bw", "control H3K27ac only", "WT signal vs loop logFC", "Hi-C paper Fig 2", "invariant", "Control only.", ""),
("lab", H+"Supplementary/S4_stripenn/scripts/04b_delta_mark_violins_bigwig.py", 4, "median-centered", "ref_bigwigs K27ac/K27me3 ctrl/mut", "log2(mut/ctrl) at stripe anchors centered on a genome-wide random median",
 "Hi-C S4 stripe violins", "invariant", "Genome-wide median centering absorbs the factor.", ""),
("lab", H+"Figure5_K119ub_K27ac_trans/scripts/38_loop_to_trans_match.py", 31, "H3K27me3Ctrl.bw", "control K27me3", "top 0.5% control K27me3 bins", "Hi-C Fig 5", "invariant", "Control rank.", ""),
("lab", H+"Figure6_strong_cPcG/scripts/build_f6d_cpcg_focal.py", 46, "top = pk[pk.bw_mean >= pk.bw_mean.quantile(1 - TOP)]", "control H2AK119ub", "top 10% by control K119ub", "Hi-C Fig 6D", "invariant", "Control rank.", ""),
("lab", H+"Figure7_ring1b/scripts/ring1b_contact_pileup_dev.py", 23, "Ring1B_ctrl.bw", "control RING1B", "peak strength for pileups", "Hi-C Fig 7", "invariant", "Control only.", ""),
("lab", H+"Figure7_ring1b/scripts/build_trans_anchors_v2.py", 32, "H3K27me3Ctrl.bw", "control K27me3 (adult, P12)", "top 0.5% control K27me3 anchors", "Hi-C Fig 7", "invariant", "Control rank.", ""),
("lab", H+"Figure5_K119ub_K27ac_trans/scripts/k119ub_trans_specificity.py", 73, "cond=\"ctrl\"", "control K119ub 25 kb signal",
 "K119ub top-10% bins by control signal; Hi-C trans gain vs background", "Hi-C Fig 5 K119ub trans gain +0.066", "invariant", "Selection on control rank; Hi-C side has its own background factor.", ""),
("lab", H+"Figure5_K119ub_K27ac_trans/scripts/class_trans_oe_matrix.py", 68, "def signal_on_cooler", "per-condition 25 kb K119ub/K27me3/K27ac signal",
 "class masks and z-scored corners computed within each condition", "Hi-C Fig 5 class matrices", "invariant", "Within-condition z-scores/ranks.", ""),
("lab", L+"mariner_hi-c/cluster/scripts/utils/pipeline_config.py", 151, "'H3K27ac_ctrl':   'H3K27acCtrl.bw'", "merged ctrl/mut K27ac/K27me3/K119ub/K27me1",
 "deepTools metagenes at loop anchors (06/09/11); left-right asymmetry (10/12)", "cluster loop figures", "sensitive",
 "Metagene heights ctrl vs mut shift (visual); asymmetry scores within a track are invariant.", ""),
("lab", L+"mariner_hi-c/lab/pipeline-scripts/media_pearson_corr/peak_extractor.r", 192, "quantile(x,.99)", "normal-development tracks", "Pearson correlation between tracks", "Parmar et al. correlation panels", "invariant", "Correlation is scale-free.", ""),
("lab", L+"mariner_hi-c/biomodal/downstream/scripts/tad_methylation/add_mecp2_tad_signal.R", 275, "mecp2_mut_mean <- compute_mean_signal(params$mut_bw", "sdsc merged MeCP2Ctrl/Mut.bw",
 "MeCP2-GST mean per TAD, ctrl and mut", "TAD methylation tables (sections 53-54 lineage)", "sensitive", "Absolute ctrl-vs-mut MeCP2-GST levels per TAD; see gst_scale.", "defer gst_scale"),
("lab", L+"mariner_hi-c/ML/cmpts/scripts/A3_epigenomic_validation.R", 187, "log2_fc = fifelse(ctrl_median > 0 & mut_median > 0,", "merged mark tracks per CALDER2 bin",
 "log2(median mut / median ctrl) per subcompartment", "CALDER2 subcompartment validation (ML project; no current manuscript claim found)", "sensitive", "Absolute genotype log ratio per class shifts by the pair offset.", ""),
("lab", L+"early-modality/viz_sections/section_65_mecp2_methylation_scale.R", 429, "wt <- wilcox.test(ctrl_sig, mut_sig)", "early-modality copy of section 65 (its own config)",
 "as biomodal section 65", "early-modality copy", "sensitive", "Same code as the biomodal version; inputs per early-modality _shared_config.R.", "defer gst_scale"),
("lab", L+"early-modality/viz_sections/section_67_mecp2_k119ub_unmethylated.R", 268, "mark_log2fcs[[mark_name]] <- log2", "early-modality copy of section 67b",
 "as biomodal section 67b", "early-modality copy", "sensitive", "Same code as the biomodal version.", ""),
# ---------------- Astra ----------------
("Astra", R+"code/core/bin_tracks.py", 42, "pyBigWig.open(str(path))", "all 194 manifest tracks", "repack to 50 bp h5 (no statistic)", "all Astra track measurements", "not-a-consumer",
 "Copies values; the supplied scale is retained (core README states tracks are relative).", ""),
("Astra", R+"code/core/measure_all.py", 25, "sig[i]=binned_average(get_signal(chrom,track),start,end)", "all 194 tracks", "interval means at 777,064 region requests + 1 kb tiles",
 "retained/regions/*.parquet used by most investigations", "not-a-consumer", "Measurement only; sensitivity depends on each downstream statistic (rows below).", ""),
("Astra", R+"investigations/acquisition/covariates.py", 87, "results[pre+'d']=results[pre+'mut']-results[pre+'ctrl']", "adult ub,k36me2,k36me3,z,zub,zac,gst,ac,me3,atac; P12 ub,ac,me3; k4 proxies",
 "lab_<stage>_<mark>_<band>_d = mean log2(track+1) mut - ctrl (ub_d, ub12_d, k36me2_d, z_d, gst_d ...)", "balancing covariates in regulatory_dna, acquisition, four_dna; selection in geography", "sensitive",
 "Level shifts by ~offset (attenuated near zero by the +1). As balancing covariates applied to both arms they are near-invariant; as selection thresholds they are sensitive.", "q5_geography_ub.tsv"),
("Astra", R+"investigations/regulatory_dna/geography.py", 58, "('rise',ub&(x.ub_d.values>=.10))", "adult H2AK119ub plotting tracks (via ub_d)",
 "select DiffBind-gain windows with ub_d>=0.10 (lab scale), then weight", "FINDINGS 'What if both groups gain H2AK119ub?' -8.62 vs +6.28; mean ub increase 0.406", "sensitive",
 "Removing the offset adds 284-294 windows per assignment (KR 822->954, Ac 2020->2176) and raises mean ub_d by ~0.16 in both arms; unweighted KR-Ac DNA contrast -19.52 -> -19.66. Astra's raw-count reselection (-7.46/+7.36) already replaces it.", "q5_geography_ub.tsv"),
("Astra", R+"investigations/masking/rematch.py", 85, "original=(x.ub_gain&~x.ub_loss&(x.ub_d>=.1)).to_numpy()", "raw H2AK119ub fragments (and the original track flag for comparison)",
 "raw-count reselection", "FINDINGS -7.46 vs +7.36", "not-a-consumer", "Selection on raw counts; the track flag is used only to report the original set.", ""),
("Astra", R+"investigations/nuclear/phenotypes.py", 78, "out[f'{age}_{m}']=np.log2((a+.25)/(b+.25))", "adult/P12 ac, ub, me3, atac, etc. (site_values.tsv.gz)",
 "per-site log2((mut+.25)/(ctrl+.25)) sign counts; library ratio-of-means effect", "nuclear/timing.md: 390/559 and 338/496 H3K27ac decreases; -0.370/-0.478; H2AK119ub +0.209/+0.213", "sensitive",
 "Depth scale: 446/559 and 376/496; -0.558/-0.667; H2AK119ub +0.454/+0.458. Group differences (+0.109, -0.004) unchanged.", "q1_ed9c.tsv"),
("Astra", R+"investigations/development/code/external_contrasts.py", 148, "ratio=np.log2(m1/m0)", "all primary tracks", "within-library late/early (or subset/subset) ratio, genotype difference",
 "FINDINGS Frank late/early H3K27ac +0.352 P12, -0.508 adult; lineage/nuclear timing contrasts", "invariant", "Ratio of two site sets in the same library cancels the factor.", ""),
("Astra", R+"investigations/nuclear/timing_strength.py", 68, "log=np.log2(signal+.25)", "adult/P12 H3K27ac", "per-stratum absolute and late/early effects",
 "'both early- and late-active sets lose adult H3K27ac on the supplied scale'", "sensitive",
 "Late/early contrasts invariant. Absolute losses deepen when the +0.15 H3K27ac offset is removed, so the stated direction is conservative; any small stated gains could vanish.", ""),
("Astra", R+"investigations/long_genes/evidence.py", 139, "z=log2(b[g.track])", "all primary tracks (gene-body means)", "per-gene genotype coefficient on log2 library means",
 "FINDINGS Brd4-minus-Etv1 contrast -0.238 H3K27ac, +0.002 H2AK119ub", "invariant", "Difference between gene sets of per-gene log effects: the library factor cancels. Per-gene absolute effects are sensitive.", ""),
("Astra", R+"investigations/polycomb/code/joint.py", 43, "q['GT1']=q.me3_d.gt(1)", "adult H3K27me3 plotting tracks", "counts of me3_d>0, >0.5, >1 at 4,752 sites",
 "polycomb group tables (exploratory; headline uses raw count model 1,897/4,752)", "sensitive",
 "Adult H3K27me3 offset +0.21 to +0.24 inflates lab-scale increases; headline counts come from the raw-fragment model, not these.", ""),
("Astra", R+"investigations/polycomb/code/joint.py", 29, "z=raw[cols].to_numpy(dtype=float)/med", "adult H3K27me3", "each library divided by its own median at reference peaks; crossing a benchmark",
 "'low endpoint' benchmark comparisons", "invariant", "Self-scaling at reference peaks (own closure: reference peaks unchanged).", ""),
("Astra", R+"investigations/polycomb/code/joint.py", 79, "cut=d[['e_me3_d','k36me2_d']].quantile([1/3,2/3])", "P12 H3K27me3, adult H3K36me2", "tercile nominations of genotype differences",
 "694-site group (41/54 new peaks); four-group DNA and RNA analyses", "near-invariant", "Rank-based; the +1 pseudocount makes the shift level-dependent.", ""),
("Astra", R+"investigations/polycomb/code/flat_groups.py", 119, "positive=d.ub_d.ge(.20).to_numpy()", "adult H2AK119ub", "threshold on ub_d", "polycomb flat-region groups (exploratory)", "sensitive",
 "Threshold on a lab-scale genotype difference; offset removal adds sites.", ""),
("Astra", R+"investigations/polycomb/code/ring_rates.py", 14, "d['positive_plot']=d.ring_d.gt(0)", "adult RING1B rnorm tracks (offset +0.08 to +0.10)", "sign of RING1B change",
 "RING1B rate tables (exploratory)", "sensitive", "RING1B offset positive: lab-scale positives are inflated.", ""),
("Astra", R+"investigations/polycomb/code/pif_tail.py", 15, "'me3_d':{'gt1':top.me3_d.gt(1)", "adult me3, ac, ub, RING1B tracks", "thresholds me3_d>1, ac_d<-0.5, ub_d>0.5, ring_d>0.5",
 "PIF tail tables (exploratory)", "sensitive", "Thresholds on lab-scale differences.", ""),
("Astra", R+"investigations/progression/switching.py", 44, "rank[v[v.condition.eq('mut')].track].mean(axis=1)-rank[v[v.condition.eq('ctrl')].track].mean(axis=1)", "all primary tracks (gene level)",
 "within-library ranks, mut minus ctrl", "progression gene histories", "invariant", "Ranks within a library are unchanged by a factor.", ""),
("Astra", R+"investigations/cohorts/region_test.py", 41, "d[K3]=mut-wt", "adult H3K36me2", "within-library rank difference", "regional model recheck", "invariant", "Ranks.", ""),
("Astra", R+"investigations/contacts/code/multi25.py", 123, "values=x-y if cg else np.log2(x/y)", "25 kb tiles, several marks", "log2(case/other) within library, genotype difference",
 "contact study subset contrasts", "invariant", "Within-library ratio.", ""),
("Astra", R+"investigations/contacts/code/joint_marks.py", 43, "np.testing.assert_allclose(mut.mean(axis=1)-ctrl.mean(axis=1),d[signal],atol=1.e-8)", "adult H3K36me2 (offset -0.05)",
 "linear mut-ctrl difference as a predictor in held-out Q2", "contacts joint-mark Q2 increments", "near-invariant", "Linear difference shifts by (f-1)*mut, partly collinear with the control level already in the model; offset is small for H3K36me2.", ""),
("Astra", R+"investigations/asymmetry/effects.py", 92, "lc,lm,rc,rm=np.log2(raw+.25).T", "all primary tracks", "right-minus-left genotype effects within a locus",
 "asymmetry study", "invariant", "Left and right arms come from the same library; pseudocount residual only.", ""),
("Astra", R+"investigations/variant/original.py", 16, "t=tracks().query", "adult H2A.Z, H2A.Zac, H2A.Zub manifest rows", "BAM identity and sequencing-run metadata", "H2A.Z run-based splits", "not-a-consumer", "Reads the manifest to locate BAMs; no track values.", ""),
("Astra", R+"investigations/architecture/code/omics.py", 25, "value=np.log2(v)", "all primary tracks at megabase regions", "log2 library signal per region; genotype and between-region contrasts",
 "architecture matched-region tables", "near-invariant", "Between-region contrasts cancel the factor; any absolute genotype change per region is sensitive.", ""),
("Astra", R+"investigations/ring_dna/features.py", 139, "scores[key+'d']=np.log2(k+1).mean(1)-scores[key+'c']", "adult preference marks and P12 ub/me3/ac (primary tracks)",
 "per-summit log2(track+1) mut-ctrl (_d) and log ratio of means (_r) as continuous predictors and balancing covariates", "ring_dna continuous models (Q2 .3264 -> .3634) and paired-weight balancing (+7.83 -> +1.34)", "near-invariant",
 "A near-constant shift of a predictor or a covariate balanced in both arms cancels; any statement that sites 'gain' a mark by these columns is sensitive.", ""),
("Astra", R+"investigations/noncg/code/panel_features.py", 57, "w=q[[t+window for t in ctr]].to_numpy().mean(1)", "adult/P12/P13 MeCP2-GST rnorm tracks",
 "GST ctrl and mut means as features; core/flank ratios; within-tile centering", "non-CG study (GST vs CAC)", "near-invariant",
 "Core-to-flank ratios and within-tile centering cancel the factor; absolute GST genotype changes are sensitive (adult GST offset -0.12; merged -0.21). See gst_scale.", ""),
("Astra", R+"investigations/specificity/prepare.py", 86, "q=fetch('atac',win,columns=['row','center','width',*TA.track])", "primary tracks incl. ATAC",
 "split-ATAC deciles and DNA contrasts; per-mark effect features log2(mean+.25) mut-ctrl (lines 95-97) plus within-library rank features", "held-out ATAC study", "near-invariant", "ATAC tracks were not percentile-scaled (offset +0.01) and deciles are within-library; other-mark effect features shift by about the mark offset but enter as balancing/prediction covariates for both arms, and Astra added rank features for this reason (line 99).", ""),
("Astra", R+"investigations/cell_identity/chromatin.py", 30, "value=np.log2(signal/base)", "all primary tracks at Eomes promoter and chr9 promoters",
 "absolute promoter genotype effects; genome-wide ranks", "cell_identity README: Eomes H3K27ac -1.13/-1.27, H2AK119ub +0.20/+0.11", "sensitive",
 "Absolute effects shift by about -offset (H3K27ac deeper loss; H2AK119ub larger gain); Eomes ranks among promoters are invariant.", ""),
# ---------------- Opus ----------------
("Opus", R+"investigations/ub_composition/code/verify_lab_scale.py", 4, "percentile-normalized", "12 plotted adult H2AK119ub tracks", "class totals on lab vs share scale",
 "OPUS_REPORT finding 1 (offset -0.276)", "by-design", "Measures the offset; reports both scales.", ""),
("Opus", R+"investigations/ub_composition/code/p99_other_marks.py", 63, "offset", "plotted H3K27ac, H3K27me3, ATAC", "p99 identity and date-paired offsets",
 "OPUS_REPORT +0.155/+0.236/+0.010", "by-design", "Measures the offset.", "track_totals.py reproduces -0.276/+0.151/+0.237"),
("Opus", R+"investigations/ub_composition/code/lab_scale_other_marks.py", 1, "lab_scale_other_marks", "plotted H3K27ac, H3K27me3, ATAC", "class sums on lab vs depth scale",
 "OPUS_REPORT table (H3K27me3 domains -0.04 lab / -0.25 depth)", "by-design", "Reports both scales.", ""),
("Opus", R+"investigations/ub_composition/code/figure_main.py", 1, "figure_main", "plotted H2AK119ub", "panel A lab-scale dots", "OPUS_REPORT main figure", "by-design", "Shows both scales.", ""),
("Opus", R+"reviews/opus_redteam/code/claim1_quantiles.py", 4, "Reads the 12 plotted adult H2AK119ub tracks", "plotted H2AK119ub", "offset under bin exclusions", "red team claim 1", "by-design", "Measures the offset.", ""),
]
rows = []
errors = []
for k, (owner, f, line, sub, tracks, stat, claim, cls, reason, quant) in enumerate(E, 1):
    p = Path(f)
    if not p.exists():
        raise FileNotFoundError(f)
    lines = p.read_text(errors="replace").splitlines()
    if line < 1 or line > len(lines) or sub not in lines[line - 1]:
        hits = [i + 1 for i, t in enumerate(lines) if sub in t]
        errors.append(f"{f}:{line} lacks {sub!r}; occurs at {hits[:5]}")
        continue
    rows.append(dict(id=f"C{k:02d}", owner=owner, file=f, line=line, tracks=tracks, statistic=stat, feeds=claim,
                     classification=cls, reason=reason, quantified=quant))
if errors:
    raise AssertionError("\n".join(errors))
out = HERE / "consumers.tsv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)
from collections import Counter
print(len(rows), "consumers written;", dict(Counter(r["classification"] for r in rows)))
