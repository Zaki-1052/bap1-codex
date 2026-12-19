# research/reviews/opus_audit/atac_counts/code/de_dates.R
# Per-collection-date replication of the genotype contrast (3 v 3 each) under the DiffBind library-size scale
# and the peak-composition (RLE) scale, plus FRiP per library, on the fullpeak universe (autosomal).
# Run: conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript code/de_dates.R
suppressMessages({library(DESeq2); library(data.table)})
R <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "results"))
cnt <- fread(file.path(R, "counts_fullpeak_q15.tsv.gz")); lib <- fread(file.path(R, "libsizes.tsv")); st <- fread(file.path(R, "library_stats.tsv"))
libs <- paste0("ATAC", rep(c("ctrl", "mut"), each = 6), 1:6)
M <- as.matrix(cnt[, ..libs])
date <- ifelse(substr(libs, nchar(libs), nchar(libs)) %in% c("1", "2", "3"), "250310", "250731")
frip <- data.table(library = libs, date = date, genotype = rep(c("ctrl", "mut"), each = 6),
                   frags_in_peaks_q15 = colSums(M), autosomal_frags_q15 = st$q15, bam_pairs_q15 = lib$reads_q15_all / 2,
                   chrM_share_q15 = round(lib$reads_q15_chrM / lib$reads_q15_all, 4))
frip[, FRiP_autosomal := round(frags_in_peaks_q15 / autosomal_frags_q15, 4)]
frip[, FRiP_vs_bam := round(frags_in_peaks_q15 / bam_pairs_q15, 4)]
fwrite(frip, file.path(R, "frip.tsv"), sep = "\t")
print(frip)
print(frip[, .(mean_FRiP_autosomal = mean(FRiP_autosomal), mean_FRiP_vs_bam = mean(FRiP_vs_bam), mean_chrM = mean(chrM_share_q15)), by = .(date, genotype)])
gm <- function(x) x / exp(mean(log(x)))
out <- list(); lfcs <- list(); pads <- list()
for (dt in c("250310", "250731")) for (sfn in c("diffbind_full_library", "RLE_peaks")) {
  j <- which(date == dt); m <- M[, j]
  cd <- data.frame(row.names = libs[j], genotype = factor(ifelse(grepl("mut", libs[j]), "mut", "ctrl"), levels = c("ctrl", "mut")))
  sf <- if (sfn == "RLE_peaks") gm(estimateSizeFactorsForMatrix(m)) else gm(lib$reads_q15_all[j] / 2)
  dds <- DESeqDataSetFromMatrix(m, cd, ~genotype); sizeFactors(dds) <- sf
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, name = "genotype_mut_vs_ctrl"); p <- r$padj; p[is.na(p)] <- 1
  lfcs[[paste(dt, sfn)]] <- r$log2FoldChange; pads[[paste(dt, sfn)]] <- p
  out[[paste(dt, sfn)]] <- data.table(date = dt, size_factors = sfn, N = nrow(m), sig = sum(p < .05), up = sum(p < .05 & r$log2FoldChange > 0),
    down = sum(p < .05 & r$log2FoldChange < 0), median_lfc = round(median(r$log2FoldChange, na.rm = TRUE), 4))
  cat(format(Sys.time(), "%H:%M:%S"), dt, sfn, "done\n")
}
o <- rbindlist(out); o[, up_share := round(up / sig, 3)]
fwrite(o, file.path(R, "de_by_date.tsv"), sep = "\t"); print(o)
# sign agreement of per-peak genotype log2FC between the two dates (same scale), all peaks and among full-model calls
calls <- fread(file.path(R, "de_calls_fullpeak.tsv.gz"))
for (sfn in c("diffbind_full_library", "RLE_peaks")) {
  a <- lfcs[[paste("250310", sfn)]]; b <- lfcs[[paste("250731", sfn)]]
  sig <- calls[[paste0(sfn, "+date_padj")]] < .05
  cat(sfn, ": Spearman r of date-specific lfc (all peaks)", round(cor(a, b, method = "spearman", use = "complete.obs"), 3),
      "; sign agreement among ~date+genotype calls (selection-dependent, not a replication test)", sum(sign(a[sig]) == sign(b[sig]), na.rm = TRUE), "/", sum(sig), "\n")
}
# Held-out replication: calls made within one date (3 v 3, FDR<0.05), sign of the log2FC estimated in the other date only.
ho <- list()
for (sfn in c("diffbind_full_library", "RLE_peaks")) for (pair in list(c("250310", "250731"), c("250731", "250310"))) {
  s <- pads[[paste(pair[1], sfn)]] < .05; la <- lfcs[[paste(pair[1], sfn)]]; lb <- lfcs[[paste(pair[2], sfn)]]
  pb <- pads[[paste(pair[2], sfn)]]
  for (dirn in c("up", "down")) {
    k <- s & (if (dirn == "up") la > 0 else la < 0)
    ho[[length(ho) + 1]] <- data.table(scale = sfn, called_in = pair[1], scored_in = pair[2], direction = dirn, n_called = sum(k),
      same_sign_in_other_date = sum(sign(lb[k]) == sign(la[k]), na.rm = TRUE),
      also_sig_same_sign_in_other_date = sum(pb[k] < .05 & sign(lb[k]) == sign(la[k]), na.rm = TRUE),
      median_lfc_other_date = round(median(lb[k], na.rm = TRUE), 4))
  }
}
ho <- rbindlist(ho); ho[, pct_same_sign := round(100 * same_sign_in_other_date / n_called, 1)]
fwrite(ho, file.path(R, "de_heldout_dates.tsv"), sep = "\t"); print(ho)
# Same test for a null peak population: peaks not called at the calling date, sign agreement expected near 50% plus any global offset
for (sfn in c("diffbind_full_library", "RLE_peaks")) {
  a <- lfcs[[paste("250310", sfn)]]; b <- lfcs[[paste("250731", sfn)]]; ns <- pads[[paste("250310", sfn)]] >= .5
  cat(sfn, ": among peaks with 250310 padj>=0.5, fraction with positive lfc at 250731:", round(mean(b[ns] > 0, na.rm = TRUE), 3), "n", sum(ns), "\n")
}
