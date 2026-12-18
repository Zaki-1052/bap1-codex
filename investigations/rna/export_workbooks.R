#!/usr/bin/env Rscript
# research/investigations/rna/export_workbooks.R
# Export the complete published-path workbook sheets and audit genotype directions.
suppressPackageStartupMessages(library(readxl))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
repos <- args[1]
rna_data <- args[2]
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, name) {
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA")
}

# STAR geneInfo uses GENCODE M10 release-specific gene IDs. Map only
# unambiguous symbols; a newer workbook annotation may differ.
annotation <- read.delim(file.path(rna_data, "index/geneInfo.tab"),
                         header = FALSE, skip = 1, col.names = c("id", "symbol", "biotype"))
stopifnot(!anyDuplicated(annotation$id))
ann_unique <- annotation[!duplicated(annotation$symbol) &
                           !duplicated(annotation$symbol, fromLast = TRUE), ]
write_tsv(annotation, "gencode_vM10_gene_annotation")

paths <- c(
  adult = file.path(repos, "mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx"),
  p12_tads = file.path(repos, "mariner_hi-c/tads/young_timepoint_rna-seq-Bap1Math1paired_ctrl_mut_Results.xlsx"),
  p12_early_modality = file.path(repos, "early-modality/data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx"),
  young_vs_adult_ctrl = file.path(dirname(dirname(rna_data)),
                           "hic/cool/cooltools/mark_saddle/rnaseq_ref/Bap1Math1paired_adult_young_Results.xlsx")
)

targets <- c("Bap1", "Tet1", "Tet2", "Tet3", "Dnmt1", "Dnmt3a", "Dnmt3b",
             "Dnmt3l", "Mecp2", "Slc23a1", "Slc23a2", "Slc2a1", "Slc2a3",
             "Tdg", "Uhrf1", "Gadd45a", "Gadd45b", "Gadd45g",
             "Idh1", "Idh2", "Idh3a", "Idh3b", "Idh3g", "Ogdh", "Ogdhl",
             "Asxl1", "Asxl2", "Asxl3", "Hcfc1", "Ogt", "Foxk1", "Foxk2",
             "Ring1", "Rnf2", "Ezh1", "Ezh2", "Eed", "Suz12",
             "Prune2", "Xkr4", "Atp2b4", "Syt1", "Iqsec3",
             "Gabra6", "Grin2c", "Cbln1", "Atoh1", "Pax6", "Neurod1",
             "Gfap", "Aqp4", "Pcp2", "Pvalb", "Mbp", "Aif1", "Ptprc")
write_tsv(data.frame(gene_symbol = targets), "candidate_gene_list")
audits <- list()
candidates <- list()
long_candidates <- list()
tables <- list()
for (label in names(paths)) {
  path <- paths[[label]]
  x <- as.data.frame(read_excel(path, sheet = "Output"))
  stopifnot(identical(names(x)[1:7],
                      c("ensembl_gene_id", "baseMean", "log2FoldChange",
                        "lfcSE", "stat", "pvalue", "padj")))
  stopifnot(!anyNA(x[[1]]), !anyDuplicated(x[[1]]))
  names(x)[1] <- "gene_symbol"
  samples <- names(x)[-(1:7)]
  if (label == "young_vs_adult_ctrl") {
    numerator <- grep("ctrl_young", samples, value = TRUE)
    denominator <- grep("ctrl_adult", samples, value = TRUE)
  } else {
    numerator <- grep("mut", samples, value = TRUE)
    denominator <- grep("ctrl", samples, value = TRUE)
  }
  stopifnot(length(c(numerator, denominator)) == length(samples))
  n <- rowMeans(x[, numerator, drop = FALSE])
  d <- rowMeans(x[, denominator, drop = FALSE])
  all_mean <- rowMeans(x[, samples, drop = FALSE])
  with_positive <- n > 0 & d > 0 & is.finite(x$log2FoldChange)
  mean_log2_ratio <- log2(n[with_positive] / d[with_positive])
  eligible <- with_positive & abs(x$log2FoldChange) > 0.25
  eligible_sign <- sign(x$log2FoldChange[eligible]) == sign(n[eligible] - d[eligible])
  # These summaries independently establish the sign of the workbook coefficients.
  audits[[label]] <- data.frame(
    contrast = label, source = path, n_features = nrow(x),
    n_numerator = length(numerator), n_denominator = length(denominator),
    numerator_samples = paste(numerator, collapse = ","),
    denominator_samples = paste(denominator, collapse = ","),
    max_abs_basemean_error = max(abs(all_mean - x$baseMean), na.rm = TRUE),
    median_abs_basemean_error = median(abs(all_mean - x$baseMean), na.rm = TRUE),
    n_positive_both = sum(with_positive),
    cor_effect_vs_mean_ratio = cor(mean_log2_ratio, x$log2FoldChange[with_positive]),
    n_direction_eligible = sum(eligible),
    n_matching_direction = sum(eligible_sign),
    n_bh_significant_up = sum(x$padj < .05 & x$log2FoldChange > 0, na.rm = TRUE),
    n_bh_significant_down = sum(x$padj < .05 & x$log2FoldChange < 0, na.rm = TRUE),
    n_bh_significant_up_1.5fold = sum(x$padj < .05 & x$log2FoldChange > log2(1.5), na.rm = TRUE),
    n_bh_significant_down_1.5fold = sum(x$padj < .05 & x$log2FoldChange < -log2(1.5), na.rm = TRUE)
  )
  x$gencode_vM10_gene_id_from_symbol <- ann_unique$id[match(x$gene_symbol, ann_unique$symbol)]
  x$mean_numerator <- n
  x$mean_denominator <- d
  x$ci95_low_log2 <- x$log2FoldChange - qnorm(.975) * x$lfcSE
  x$ci95_high_log2 <- x$log2FoldChange + qnorm(.975) * x$lfcSE
  # Keep exact workbook names for the DESeq2 statistics and sample values.
  write_tsv(x, paste0(label, "_genes"))
  tables[[label]] <- x
  xc <- x[match(targets, x$gene_symbol), c("gene_symbol", "gencode_vM10_gene_id_from_symbol",
                                              names(x)[2:7], "mean_numerator", "mean_denominator",
                                              "ci95_low_log2", "ci95_high_log2")]
  xc$present_in_output <- !is.na(xc$gene_symbol)
  xc$gene_symbol <- targets
  xc$contrast <- label
  candidates[[label]] <- xc
  selected <- x[x$gene_symbol %in% targets, ]
  long_candidates[[label]] <- do.call(rbind, lapply(samples, function(sample) {
    data.frame(contrast = label, gene_symbol = selected$gene_symbol, sample = sample,
               condition = if (sample %in% numerator) "numerator" else "denominator",
               workbook_normalized_count = selected[[sample]])
  }))
}
write_tsv(do.call(rbind, audits), "workbook_audit")
write_tsv(do.call(rbind, candidates), "workbook_candidates")
write_tsv(do.call(rbind, long_candidates), "workbook_candidate_sample_counts")

# Compare the shared P12 libraries across the two historical releases.
p12_a <- tables$p12_tads
p12_b <- tables$p12_early_modality
common <- intersect(p12_a$gene_symbol, p12_b$gene_symbol)
pa <- p12_a[match(common, p12_a$gene_symbol), ]
pb <- p12_b[match(common, p12_b$gene_symbol), ]
sample_labels <- function(x) {
  col <- grep("ctrl|mut", names(x), value = TRUE)
  ids <- sub("^young_(ctrl|mut)_([0-9]+)$", "\\1_\\2", col)
  ids <- sub("^(ctrl|mut)_([0-9]+)_P12$", "\\1_\\2", ids)
  setNames(col, ids)
}
sa <- sample_labels(pa)
sb <- sample_labels(pb)
identical_ids <- intersect(names(sa), names(sb))
library_ratios <- do.call(rbind, lapply(identical_ids, function(id) {
  x <- pa[[sa[[id]]]]
  y <- pb[[sb[[id]]]]
  ratio <- y[x > 0 & y > 0] / x[x > 0 & y > 0]
  data.frame(sample = id, n_nonzero_both = length(ratio),
             median_ratio_earlymod_vs_tads = median(ratio),
             min_ratio = min(ratio), max_ratio = max(ratio),
             cor_raw = cor(x,y), zero_pattern_identical = all((x==0) == (y==0)))
}))
write_tsv(library_ratios, "p12_shared_library_audit")
write_tsv(data.frame(gene_symbol = common, tads_log2fc = pa$log2FoldChange,
                     tads_padj = pa$padj, earlymod_log2fc = pb$log2FoldChange,
                     earlymod_padj = pb$padj), "p12_workbook_gene_comparison")
sessionInfo()
