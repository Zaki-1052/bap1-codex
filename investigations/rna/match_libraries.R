#!/usr/bin/env Rscript
# research/investigations/rna/match_libraries.R
# Identify old workbook/library correspondences by within-genotype expression
# fingerprints, preserving ambiguous matches. These are computational matches.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
out <- args[1]
write_tsv <- function(x, name) {
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA")
}
old <- read.delim(file.path(out, "adult_genes.tsv"))
te <- read.delim(file.path(out, "adult_te_genes.tsv"))
unique_symbols <- !duplicated(te$gene_symbol) & !duplicated(te$gene_symbol, fromLast = TRUE)
te <- te[unique_symbols & !is.na(te$baseMean),]
genes <- intersect(old$gene_symbol, te$gene_symbol)
old <- old[match(genes, old$gene_symbol),]
te <- te[match(genes, te$gene_symbol),]
stopifnot(identical(old$gene_symbol, te$gene_symbol))
comparisons <- list()
for (group in c("ctrl", "mut")) {
  old_samples <- grep(paste0("^", group), names(old), value = TRUE)
  tea <- paste0("^normalized_.*", ifelse(group == "ctrl", "Ctrl", "Mut"), "[0-9]+$")
  te_samples <- grep(tea, names(te), value = TRUE)
  stopifnot(length(old_samples) == 7, length(te_samples) == 7)
  xo <- as.matrix(old[,old_samples])
  xt <- as.matrix(te[,te_samples])
  # High-abundance genes support less noisy within-group residuals.
  sufficient <- rowMeans(xo) > 50 & rowMeans(xt) > 50
  xo <- log2(xo[sufficient,] + 1)
  xt <- log2(xt[sufficient,] + 1)
  ro <- xo - rowMeans(xo)
  rt <- xt - rowMeans(xt)
  corrs <- cor(ro, rt)
  write_tsv(data.frame(old_library = rownames(corrs), corrs),
            paste0("adult_workbook_te_", group, "_fingerprint_correlations"))
  match1 <- apply(corrs, 1, which.max)
  match2 <- apply(corrs, 2, which.max)
  comparisons[[group]] <- do.call(rbind, lapply(seq_along(match1), function(i) {
    order_corr <- order(corrs[i,], decreasing = TRUE)
    data.frame(genotype = group, workbook_sample = rownames(corrs)[i],
               te_sample = sub("normalized_", "", colnames(corrs)[match1[i]]),
               n_genes = sum(sufficient), correlation = corrs[i,match1[i]],
               next_best_correlation = corrs[i,order_corr[2]],
               mutual_best = match2[match1[i]] == i)
  }))
}
mapping <- do.call(rbind, comparisons)
meta <- read.delim(file.path(out, "public_rnaseq_biology.tsv"))
meta <- meta[match(mapping$te_sample, meta$public_name), ]
stopifnot(!anyNA(meta$accession))
mapping <- cbind(mapping, meta)
write_tsv(mapping, "adult_workbook_te_library_matches")
