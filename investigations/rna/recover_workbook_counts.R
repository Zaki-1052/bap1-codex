#!/usr/bin/env Rscript
# research/investigations/rna/recover_workbook_counts.R
# Recover an integer grid for the visible normalized columns only. The
# released workbooks omit many features, so these are inferred counts of
# the reported rows, not a full original DESeq2 input matrix.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
out <- args[1]
write_tsv <- function(x, name) {
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA")
}
audits <- list()
inferred <- list()
for (label in c("adult", "p12_tads", "p12_early_modality", "young_vs_adult_ctrl")) {
  x <- read.delim(file.path(out, paste0(label, "_genes.tsv")))
  counts <- x[, grep("ctrl|mut", names(x), value = TRUE)]
  audit <- do.call(rbind, lapply(names(counts), function(sample) {
    normalized <- counts[[sample]]
    step <- min(normalized[normalized > 0])
    grid <- normalized / step
    residual <- abs(grid - round(grid))
    stopifnot(max(residual) < 1e-6)
    counts[[sample]] <<- round(grid)
    data.frame(contrast = label, sample = sample, n_reported = length(normalized),
               n_step = sum(abs(normalized - step) < 1e-8), min_positive = step,
               inferred_size_factor = 1 / step,
               max_integer_residual = max(residual))
  }))
  audits[[label]] <- audit
  counts$gene_symbol <- x$gene_symbol
  inferred[[label]] <- counts
  write_tsv(counts[, c("gene_symbol", setdiff(names(counts), "gene_symbol"))],
            paste0(label, "_inferred_integer_counts"))
}
write_tsv(do.call(rbind, audits), "workbook_inferred_size_factors")

# Verify exact overlap of older workbook count grids across different
# comparisons, including genotype contrasts and age-only controls.
names(inferred$p12_tads) <- sub("^young_", "", names(inferred$p12_tads))
names(inferred$p12_early_modality) <- sub("_P12$", "", names(inferred$p12_early_modality))
a <- inferred$young_vs_adult_ctrl
young <- a[, c("gene_symbol", grep("young", names(a), value = TRUE))]
names(young) <- sub("ctrl_young", "ctrl_", names(young))
adult <- a[, c("gene_symbol", grep("adult", names(a), value = TRUE))]
names(adult) <- sub("ctrl_adult", "ctrl", names(adult))
pairs <- list(early_versions = list(inferred$p12_tads, inferred$p12_early_modality),
              young_tads_vs_age = list(inferred$p12_tads, young),
              young_earlymod_vs_age = list(inferred$p12_early_modality, young),
              adult_genotype_vs_age = list(inferred$adult, adult))
comparison <- do.call(rbind, lapply(names(pairs), function(label) {
  p <- pairs[[label]]
  genes <- intersect(p[[1]]$gene_symbol, p[[2]]$gene_symbol)
  common_samples <- setdiff(intersect(names(p[[1]]), names(p[[2]])), "gene_symbol")
  m1 <- as.matrix(p[[1]][match(genes, p[[1]]$gene_symbol), common_samples, drop = FALSE])
  m2 <- as.matrix(p[[2]][match(genes, p[[2]]$gene_symbol), common_samples, drop = FALSE])
  data.frame(comparison = label, shared_genes = length(genes),
             shared_samples = length(common_samples), n_values = length(m1),
             n_identical = sum(m1==m2), max_abs_difference = max(abs(m1-m2)))
}))
write_tsv(comparison, "workbook_inferred_integer_overlap")
