# research/reviews/opus_audit/gst_runs/code/handoff_param.R
# Parameterized copy of research/reviews/audit_methylation/correct_gene_handoff.R
# (unchanged logic) for the gst_runs audit. Changes, all marked "GST_RUNS":
#   arg 3: path to an annotated GST table (default: the Feb lab table);
#   arg 4: nearest-TSS tie rule, "source" (legacy: first row of the FDR-sorted
#          table) or "position" (lower genomic start first);
#   arg 5: optional file of gene symbols; the §74 universe is restricted to them.
# Original header follows.
# Replacement for the gene-summary handoff consumed by legacy sections 59, 60,
# 74, 76, 78 and 86. Writes separate auditable tables to a user-supplied folder.
# The source tree is read-only. All-assigned GST status and DNA coordination
# are calculated independently. A gene is eligible for their joint comparison
# only when it has both measurements.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript handoff_param.R <codex root> <output folder> [gst table] [source|position] [restrict genes file]")
}
root <- normalizePath(args[1L], mustWork = TRUE)
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
downstream <- file.path(root, "repos", "mariner_hi-c", "biomodal", "downstream")
tables <- file.path(downstream, "plots", "visualizations", "tables")
q_threshold <- 0.05

read_tsv <- function(path) {
  read.delim(path, quote = "", comment.char = "", stringsAsFactors = FALSE,
             check.names = FALSE)
}
write_tsv <- function(df, filename) {
  write.table(df, file.path(out, filename), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}

# Independent GST peak assignment summary. Peak-level p-values are preserved
# with the peak from which the direction originated. The peak weighting is
# descriptive only. GST peak association does not establish gene-body coverage.
gst_path <- file.path(root, "repos", "mariner_hi-c", "peaks",
                      "mecp2", "MeCP2_annotated.txt")
if (length(args) >= 3L && nzchar(args[3L])) gst_path <- args[3L]  # GST_RUNS
tie_rule <- if (length(args) >= 4L) args[4L] else "source"         # GST_RUNS
stopifnot(tie_rule %in% c("source", "position"))                   # GST_RUNS
cat("GST table:", gst_path, " tie rule:", tie_rule, "\n")          # GST_RUNS
gst <- if (grepl("\\.gz$", gst_path)) read.delim(gzfile(gst_path), quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE) else read_tsv(gst_path)  # GST_RUNS
gst$seqnames <- as.character(gst$seqnames)                         # GST_RUNS
required_gst <- c("seqnames", "start", "end", "SYMBOL", "Fold", "FDR",
                  "Conc", "distanceToTSS", "annotation")
stopifnot(all(required_gst %in% names(gst)),
          anyDuplicated(gst[c("seqnames", "start", "end")]) == 0L)
gst <- gst[!is.na(gst$SYMBOL) & nzchar(gst$SYMBOL), ]
stopifnot(all(is.finite(gst$Fold)),
          all(is.finite(gst$FDR)), all(gst$FDR >= 0 & gst$FDR <= 1),
          all(is.finite(gst$Conc)), all(is.finite(gst$distanceToTSS)))
gst$n_up <- as.integer(gst$FDR < q_threshold & gst$Fold > 0)
gst$n_down <- as.integer(gst$FDR < q_threshold & gst$Fold < 0)
gst$weight <- 2^gst$Conc
stopifnot(all(is.finite(gst$weight)), all(gst$weight > 0))
gst$abs_distance <- abs(gst$distanceToTSS)

# The first source row resolves exact nearest-TSS ties, matching the legacy
# which.min behavior. Store the selected peak coordinates for audit.
nearest_search <- if (tie_rule == "source") order(gst$abs_distance, method = "radix") else
  order(gst$abs_distance, gst$seqnames, gst$start, method = "radix")  # GST_RUNS
nearest <- gst[nearest_search, ]
nearest <- nearest[!duplicated(nearest$SYMBOL), ]
summary <- lapply(split(gst, gst$SYMBOL), function(p) {
  c(n = nrow(p), n_up = sum(p$n_up), n_down = sum(p$n_down),
    mean_fold = mean(p$Fold), weighted_fold = sum(p$Fold * p$weight) / sum(p$weight))
})
aggregated <- as.data.frame(do.call(rbind, summary))
aggregated$gene <- rownames(aggregated)
rownames(aggregated) <- NULL
names(aggregated) <- c("mecp2_n_peaks", "mecp2_n_up", "mecp2_n_down",
                       "mecp2_mean_fold", "mecp2_weighted_fold", "gene")
selected <- nearest[c("SYMBOL", "Fold", "FDR", "seqnames", "start", "end",
                      "annotation", "distanceToTSS")]
names(selected) <- c("gene", "mecp2_nearest_fold", "mecp2_nearest_fdr",
                     "GST_peak_chr", "GST_peak_start", "GST_peak_end",
                     "GST_annotation", "GST_distance_to_TSS")
all_assigned <- merge(aggregated, selected, by = "gene")
stopifnot(nrow(all_assigned) == length(unique(gst$SYMBOL)))
all_assigned$GST_nearest_direction <- ifelse(
  all_assigned$mecp2_nearest_fdr >= q_threshold, "below_threshold",
  ifelse(all_assigned$mecp2_nearest_fold > 0, "gain",
         ifelse(all_assigned$mecp2_nearest_fold < 0, "loss", "zero")))
all_assigned$GST_any_direction <- ifelse(
  all_assigned$mecp2_n_up > 0 & all_assigned$mecp2_n_down > 0, "both",
  ifelse(all_assigned$mecp2_n_up > 0, "gain_only",
         ifelse(all_assigned$mecp2_n_down > 0, "loss_only", "below_threshold")))
write_tsv(all_assigned, "mecp2_gene_level_all_assigned.tsv")

# DNA-only coordination. Use one exact interval per record to guarantee that
# both chemical changes refer to the same genomic locus. Symbol-level outputs
# exclude genuinely ambiguous symbols instead of choosing separate q minima.
dmr_dir <- file.path(downstream, "modality", "outputs", "run-5",
                     "outputs_CG", "Results", "gencode.vM25.mouse.genes.annotation",
                     "DMR_20260402_191818")
load_component <- function(mark) {
  path <- file.path(dmr_dir, paste0("DMR_", mark,
                                     "_control__mutant_20260402_191818.bed"))
  d <- read_tsv(path)
  required <- c("Chromosome", "Start", "End", "Name", "mean_mod_group_1",
                "mean_mod_group_2", "mod_difference", "dmr_qvalue")
  stopifnot(all(required %in% names(d)),
            all(abs(d$mean_mod_group_2 - d$mean_mod_group_1 - d$mod_difference) < 1e-10))
  d <- unique(d[required])
  names(d) <- c("chrom", "start", "end", "gene", paste0(mark, c("_ctrl","_mut","_diff","_q")))
  d$chrom <- ifelse(startsWith(d$chrom, "chr"), as.character(d$chrom), paste0("chr", d$chrom))
  stopifnot(all(d$start < d$end),
            anyDuplicated(d[c("chrom","start","end","gene")]) == 0L)
  d
}
mc <- load_component("mc")
hmc <- load_component("hmc")
paired <- merge(mc, hmc, by = c("chrom", "start", "end", "gene"))
stopifnot(nrow(paired) == nrow(mc), nrow(paired) == nrow(hmc))
paired$cg_coordination <- with(paired, mc_q < q_threshold & mc_diff > 0 &
                                     hmc_q < q_threshold & hmc_diff < 0)
paired$cg_reverse <- with(paired, mc_q < q_threshold & mc_diff < 0 &
                                 hmc_q < q_threshold & hmc_diff > 0)
paired$symbol_is_unique <- !(duplicated(paired$gene) | duplicated(paired$gene, fromLast = TRUE))
write_tsv(paired, "cg_coordination_interval_calls.tsv")
dna <- paired[paired$symbol_is_unique, ]
stopifnot(anyDuplicated(dna$gene) == 0L)
write_tsv(dna, "cg_coordination_unique_symbols.tsv")
write_tsv(paired[!paired$symbol_is_unique, ], "cg_multilocus_symbols.tsv")

# Rebuild the old §59 master from the K119ub table and independent inputs.
# Coordinates remain identified by their source assay.
k119 <- read_tsv(file.path(downstream, "data", "k119ub_gene_signal.tsv"))
k119$gene <- k119$symbol
stopifnot(anyDuplicated(k119$gene) == 0L)
names(k119)[match(c("chr","start","end"), names(k119))] <-
  c("K119ub_gene_chr", "K119ub_gene_start", "K119ub_gene_end")
hist <- read_tsv(file.path(tables, "diffbind_gene_level_all_marks.tsv"))
hist_fields <- c("gene", "chromatin_state", "k27ac_fold", "k27ac_fdr",
                 "k27me3_fold", "k27me3_fdr", "k119ub_fold", "k119ub_fdr")
stopifnot(all(hist_fields %in% names(hist)), anyDuplicated(hist$gene) == 0L)
master <- merge(k119, all_assigned, by = "gene", all.x = TRUE, sort = FALSE)
master <- merge(master, dna, by = "gene", all.x = TRUE, sort = FALSE)
master <- merge(master, hist[hist_fields], by = "gene", all.x = TRUE, sort = FALSE)
stopifnot(nrow(master) == nrow(k119), anyDuplicated(master$gene) == 0L)
master$GST_tested <- !is.na(master$mecp2_nearest_fdr)
master$CG_tested <- !is.na(master$mc_q) & !is.na(master$hmc_q)
master$GST_nearest_direction[!master$GST_tested] <- "no_assigned_peak"
master$GST_any_direction[!master$GST_tested] <- "no_assigned_peak"
write_tsv(master, "59_quadrant_master_corrected.tsv")

# Directly comparable descriptive profiles using the entire measured genic GST
# population, independent of CG DMR significance. Report the denominator for
# each mark. Genes lacking GST assignment remain an explicit category.
profile_marks <- c("gb_log2fc", "k119ub_fold", "mc_diff", "hmc_diff",
                   "k27ac_fold", "k27me3_fold")
profile <- function(status_column) {
  groups <- split(master, master[[status_column]])
  records <- lapply(names(groups), function(group) {
    d <- groups[[group]]
    do.call(rbind, lapply(profile_marks, function(mark) {
      z <- d[[mark]]
      if (mark == "gb_log2fc") z <- z[d$gb_signal_class == "quantifiable"]
      z <- z[is.finite(z)]
      data.frame(definition = status_column, GST_group = group,
                 mark = mark, n_all = nrow(d), n_measured = length(z),
                 mean = if (length(z)) mean(z) else NA_real_,
                 median = if (length(z)) median(z) else NA_real_,
                 n_positive = sum(z > 0), n_negative = sum(z < 0))
    }))
  })
  do.call(rbind, records)
}
write_tsv(rbind(profile("GST_nearest_direction"), profile("GST_any_direction")),
          "60_gst_profiles_corrected.tsv")

# §74. Eligibility for the three-set figure is the intersection of measured
# DNA and GST gene-association summaries. For assessments of individual DNA
# effects use all eligible DNA records, including those without assigned GST.
joint <- master[master$CG_tested & master$GST_tested, ]
if (length(args) >= 5L && nzchar(args[5L])) {                       # GST_RUNS
  keep <- readLines(args[5L])                                        # GST_RUNS
  cat("Restricting the §74 universe to", length(keep), "listed symbols; before", nrow(joint)) # GST_RUNS
  joint <- joint[joint$gene %in% keep, ]                             # GST_RUNS
  cat(", after", nrow(joint), "\n")                                  # GST_RUNS
}
neuronal <- read_tsv(file.path(tables, "72_neuronal_gene_set_go_derived.tsv"))$gene
joint$is_neuronal <- joint$gene %in% neuronal
stopifnot(!anyNA(joint$cg_coordination), !anyNA(joint$GST_nearest_direction))
joint$GST_nearest_gain <- joint$GST_nearest_direction == "gain"
joint$GST_any_gain <- joint$GST_any_direction %in% c("gain_only","both")
write_tsv(joint, "74_measured_gene_universe_corrected.tsv")
write_tsv(as.data.frame(with(joint, table(is_neuronal,cg_coordination,GST_nearest_gain))),
          "74_exclusive_overlap_corrected.tsv")
fisher_record <- function(a,b,population,contrast) {
  stopifnot(!anyNA(a), !anyNA(b))
  t <- matrix(c(sum(a&b), sum(a&!b), sum(!a&b), sum(!a&!b)), nrow = 2L, byrow = TRUE)
  fit <- fisher.test(t)
  data.frame(population = population, comparison = contrast,
             a_and_b = t[1L,1L], a_only = t[1L,2L],
             b_only = t[2L,1L], neither = t[2L,2L],
             n = sum(t), OR = unname(fit$estimate), CI_lo = fit$conf.int[1L],
             CI_hi = fit$conf.int[2L], p_value = fit$p.value)
}
j <- "GST and CG measured, unique paired symbol interval"
p <- rbind(
  fisher_record(joint$GST_nearest_gain, joint$cg_coordination, j, "GST nearest gain x CG coordinated"),
  fisher_record(joint$GST_any_gain, joint$cg_coordination, j, "Any GST gain x CG coordinated"),
  fisher_record(joint$is_neuronal, joint$cg_coordination, j, "Neuronal x CG coordinated"),
  fisher_record(joint$is_neuronal, joint$GST_nearest_gain, j, "Neuronal x GST nearest gain")
)
write_tsv(p, "74_pairwise_associations_corrected.tsv")
cat(sprintf("GST assigned symbols %d\n", nrow(all_assigned)))
cat(sprintf("DNA interval records %d, coordinated %d, ambiguous-symbol records %d\n",
            nrow(paired), sum(paired$cg_coordination), sum(!paired$symbol_is_unique)))
cat(sprintf("DNA unique symbols %d, coordinated %d. Both assays measured %d\n",
            nrow(dna), sum(dna$cg_coordination), nrow(joint)))
print(p, row.names = FALSE)
