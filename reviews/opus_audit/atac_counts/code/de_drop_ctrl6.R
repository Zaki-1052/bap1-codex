# research/reviews/opus_audit/atac_counts/code/de_drop_ctrl6.R
# Sensitivity: genotype_sweep_chromatin flags ATAC ctrl6 as mutant-level at the Bap1 floxed core.
# Repeat the date-250731 and pooled contrasts without ctrl6 on the library-size and RLE scales (fullpeak universe).
suppressMessages({library(DESeq2); library(data.table)})
R <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "results"))
cnt <- fread(file.path(R, "counts_fullpeak_q15.tsv.gz")); lib <- fread(file.path(R, "libsizes.tsv"))
libs <- paste0("ATAC", rep(c("ctrl", "mut"), each = 6), 1:6)
date <- ifelse(substr(libs, nchar(libs), nchar(libs)) %in% c("1", "2", "3"), "250310", "250731")
gm <- function(x) x / exp(mean(log(x)))
out <- list()
for (sel in c("250731_without_ctrl6", "all_without_ctrl6")) for (sfn in c("diffbind_full_library", "RLE_peaks")) {
  j <- which(libs != "ATACctrl6" & (sel == "all_without_ctrl6" | date == "250731"))
  m <- as.matrix(cnt[, libs[j], with = FALSE])
  cd <- data.frame(row.names = libs[j], genotype = factor(ifelse(grepl("mut", libs[j]), "mut", "ctrl"), levels = c("ctrl", "mut")), date = factor(date[j]))
  sf <- if (sfn == "RLE_peaks") gm(estimateSizeFactorsForMatrix(m)) else gm(lib$reads_q15_all[j] / 2)
  des <- if (sel == "all_without_ctrl6") ~date + genotype else ~genotype
  dds <- DESeqDataSetFromMatrix(m, cd, des); sizeFactors(dds) <- sf
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, name = "genotype_mut_vs_ctrl"); p <- r$padj; p[is.na(p)] <- 1
  out[[paste(sel, sfn)]] <- data.table(subset = sel, size_factors = sfn, n_libraries = length(j), N = nrow(m), sig = sum(p < .05),
    up = sum(p < .05 & r$log2FoldChange > 0), down = sum(p < .05 & r$log2FoldChange < 0), median_lfc = round(median(r$log2FoldChange, na.rm = TRUE), 4))
  cat(format(Sys.time(), "%H:%M:%S"), sel, sfn, "done\n")
}
o <- rbindlist(out); o[, up_share := round(up / sig, 3)]; fwrite(o, file.path(R, "de_drop_ctrl6.tsv"), sep = "\t"); print(o)
