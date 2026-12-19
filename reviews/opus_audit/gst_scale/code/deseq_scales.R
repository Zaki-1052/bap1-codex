# research/reviews/opus_audit/gst_scale/code/deseq_scales.R
# DESeq2 on the recounted adult GST DiffBind windows under alternative per-library size factors.
# Mirrors DiffBind 3.16 defaults: DESeqDataSetFromMatrix(design ~ Condition), fixed sizeFactors,
# estimateDispersions(fitType = "local"), nbinomWaldTest; contrast mut vs ctrl; BH padj.
# Calls are counted at padj < 0.05 by sign of the unshrunk MLE log2FC (shrinkage does not change padj).
# Usage: Rscript deseq_scales.R <set> <scale> <design: cond|batch_cond> <out_dir> <scratch>
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
set <- args[1]; scale <- args[2]; design <- args[3]; out_dir <- args[4]; scr <- args[5]
cnt <- read.delim(gzfile(file.path(scr, paste0("deseq_counts_", set, ".tsv.gz"))), check.names = FALSE)
ids <- cnt$peak_id; cnt$peak_id <- NULL
cnt <- as.matrix(cnt); rownames(cnt) <- ids
cd <- read.delim(file.path(scr, paste0("deseq_coldata_", set, ".tsv")), colClasses = c(batch = "character"))
rownames(cd) <- cd$track
stopifnot(identical(rownames(cd), colnames(cnt)))
cd$Condition <- factor(cd$genotype, levels = c("ctrl", "mut"))
cd$batch <- factor(cd$batch)
f <- if (design == "cond") ~ Condition else ~ batch + Condition
dds <- suppressMessages(DESeqDataSetFromMatrix(cnt, cd, f))
if (scale == "rle_peaks") {
  dds <- estimateSizeFactors(dds)
} else {
  s <- cd[[paste0("sf_", scale)]]
  stopifnot(all(is.finite(s)), all(s > 0))
  sizeFactors(dds) <- s / exp(mean(log(s)))
}
dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE)
dds <- nbinomWaldTest(dds, quiet = TRUE)
r <- results(dds, contrast = c("Condition", "mut", "ctrl"))
r$pvalue[is.na(r$pvalue)] <- 1; r$padj[is.na(r$padj)] <- 1
out <- data.frame(peak_id = ids, log2FC = r$log2FoldChange, lfcSE = r$lfcSE, stat = r$stat,
                  pvalue = r$pvalue, padj = r$padj, baseMean = r$baseMean)
tag <- paste(set, scale, design, sep = "__")
write.table(out, gzfile(file.path(scr, paste0("deseq_", tag, ".tsv.gz"))), sep = "\t", quote = FALSE, row.names = FALSE)
sf <- sizeFactors(dds)
summ <- data.frame(set = set, scale = scale, design = design, n_windows = nrow(out),
                   up = sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE),
                   down = sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE),
                   median_log2FC = median(out$log2FC, na.rm = TRUE),
                   sf = paste(sprintf("%s=%.4f", names(sf), sf), collapse = ";"))
write.table(summ, file.path(out_dir, paste0("deseq_summary__", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
print(summ[, 1:7])
