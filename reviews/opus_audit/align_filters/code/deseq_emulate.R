# research/reviews/opus_audit/align_filters/code/deseq_emulate.R
# Emulate DiffBind 3.16 dba.analyze (DESeq2, DBA_NORM_DEFAULT -> library-size factors
# lib / mean(lib) with full library size, estimateDispersions(fitType = "local"),
# nbinomWaldTest, results() with default independent filtering; padj NA -> 1) on count
# matrices produced by diffbind_counts.py under each read-filter setting.
# Usage: Rscript deseq_emulate.R PREFIX LIBTABLE SETTINGS(comma list) OUTPREFIX
suppressMessages({library(DESeq2); library(BiocParallel)})
register(SerialParam())
a <- commandArgs(trailingOnly = TRUE)
prefix <- a[1]; libtable <- a[2]; settings <- strsplit(a[3], ",")[[1]]; outprefix <- a[4]
libs <- read.delim(libtable, stringsAsFactors = FALSE)
lsz <- read.delim(paste0(prefix, "_libsizes.tsv"), stringsAsFactors = FALSE)
summ <- list()
for (s in settings) {
  cnt <- read.delim(gzfile(paste0(prefix, "_counts_", s, ".tsv.gz")), check.names = FALSE)
  site <- cnt$site
  m <- as.matrix(cnt[, libs$column])
  storage.mode(m) <- "integer"
  cd <- data.frame(row.names = libs$column, Condition = factor(libs$condition, levels = c("ctrl", "mut")))
  dds <- suppressMessages(DESeqDataSetFromMatrix(m, cd, ~Condition))
  L <- lsz[lsz$setting == s, ]
  lib <- L$libsize_reads_div2[match(libs$column, L$column)]
  sizeFactors(dds) <- lib / mean(lib)
  dds <- suppressMessages(estimateDispersions(dds, fitType = "local"))
  dds <- suppressMessages(nbinomWaldTest(dds))
  r <- results(dds, contrast = c("Condition", "mut", "ctrl"))
  p <- r$pvalue; p[is.na(p)] <- 1
  q <- r$padj; q[is.na(q)] <- 1
  out <- data.frame(site = site, baseMean = r$baseMean, log2FC = r$log2FoldChange, pvalue = p, padj = q)
  write.table(out, gzfile(paste0(outprefix, "_deseq_", s, ".tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
  summ[[s]] <- data.frame(setting = s, n_sites = nrow(out), n_fdr05 = sum(q < 0.05),
                          n_up = sum(q < 0.05 & out$log2FC > 0), n_down = sum(q < 0.05 & out$log2FC < 0),
                          size_factors = paste(round(lib / mean(lib), 4), collapse = ","))
  cat(sprintf("%s: %d sites, %d FDR<0.05 (%d up, %d down)\n", s, nrow(out), sum(q < 0.05),
              sum(q < 0.05 & out$log2FC > 0), sum(q < 0.05 & out$log2FC < 0)))
}
write.table(do.call(rbind, summ), paste0(outprefix, "_deseq_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")
