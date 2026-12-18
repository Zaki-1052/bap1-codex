#!/usr/bin/env Rscript
# research/investigations/rna/reanalyze_te.R
# Reproduce the observed adult TEtranscripts DESeq2 analysis at the raw count level.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2)
rna_data <- args[1]
out <- args[2]
write_tsv <- function(x, name) {
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA")
}
counts <- read.delim(file.path(rna_data, "TE_analysis/260530_results/TE_analysis.cntTable"),
                     row.names = 1, check.names = FALSE)
samples <- sub(".*(RNAseqLate(Ctrl|Mut)[0-9]+)_Aligned.*", "\\1", names(counts))
expected <- c(paste0("RNAseqLateMut", 1:7), paste0("RNAseqLateCtrl", 1:7))
stopifnot(identical(samples, expected), !anyDuplicated(rownames(counts)),
          all(is.finite(as.matrix(counts))), min(counts) >= 0)
names(counts) <- samples
coldata <- data.frame(row.names = samples, condition = factor(ifelse(grepl("Mut", samples), "Mut", "Ctrl")))
# Precisely reconstruct the original all-feature DESeq2 input. TE features
# influence size factors, dispersions and adjustment, as in the lab's execution.
retained_features <- rowSums(counts) >= 10
dds <- DESeqDataSetFromMatrix(round(counts[retained_features, ]), coldata, design = ~condition)
dds <- DESeq(dds)
result <- as.data.frame(results(dds, contrast = c("condition", "Mut", "Ctrl")))
result$feature <- rownames(result)
source <- read.csv(file.path(rna_data, "TE_analysis/260530_results/TE_DESeq2_results.csv"))
stopifnot(!anyDuplicated(source$feature), setequal(source$feature, result$feature))
source <- source[match(result$feature, source$feature), ]
for (col in c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")) {
  cat(col, "max abs difference", max(abs(source[[col]] - result[[col]]), na.rm = TRUE),
      "same NA", identical(is.na(source[[col]]), is.na(result[[col]])), "\n")
}
annotation <- read.delim(file.path(out, "gencode_vM10_genes_bed_coordinates.tsv"))
normalized <- as.data.frame(counts(dds, normalized=TRUE))
raw_genes <- counts[rownames(counts) %in% annotation$gene_id, ]
ann <- annotation[match(rownames(raw_genes), annotation$gene_id), ]
stat_cols <- c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")
legacy <- source[match(ann$gene_id, source$feature), stat_cols]
legacy$ci95_low_log2 <- legacy$log2FoldChange - qnorm(.975)*legacy$lfcSE
legacy$ci95_high_log2 <- legacy$log2FoldChange + qnorm(.975)*legacy$lfcSE
norm <- normalized[match(ann$gene_id, rownames(normalized)), ]
rownames(norm) <- rownames(ann)
rownames(legacy) <- rownames(ann)
names(raw_genes) <- paste0("raw_", names(raw_genes))
names(norm) <- paste0("normalized_", names(norm))
rownames(raw_genes) <- rownames(ann)
genes <- cbind(ann, legacy, raw_genes, norm)
write_tsv(genes, "adult_te_genes")
write_tsv(data.frame(sample = samples, condition = coldata$condition, size_factor = sizeFactors(dds)),
          "adult_te_size_factors")

targets <- read.delim(file.path(out, "candidate_gene_list.tsv"))
selected <- genes[genes$gene_symbol %in% targets$gene_symbol, ]
write_tsv(selected, "adult_te_candidates")
cat("Raw features", nrow(counts), "filtered features", sum(retained_features),
    "gene features", nrow(genes), "gene features with source stats", sum(!is.na(legacy$baseMean)), "\n")
cat("Noninteger TE-transcript count cells", sum(counts != round(counts)), "\n")
sessionInfo()
