# research/reviews/opus_audit/parmar_method/verify/code/fragment_limma.R
# Raw-fragment depth scale (equal unique MAPQ>=30 autosomal fragment count per library) with the
# Parmar-style statistic, plus per-date and unpaired offsets of the lab percentile tracks relative
# to (a) equal track totals and (b) equal unique fragment counts.
# Usage: Rscript fragment_limma.R <results_dir>
suppressPackageStartupMessages(library(limma))
d <- commandArgs(TRUE)[1]
libs <- c(paste0("Ctrl", 1:6), paste0("Mut", 1:6))
dates <- c("2023-09-27", "2024-01-03", "2024-07-25", "2024-07-25", "2025-05-14", "2025-05-14")
grp <- factor(rep(c("ctrl", "mut"), each = 6))
ft <- read.delim(file.path(d, "fragment_totals.tsv")); N <- setNames(ft$n_unique_q30_chr1_19, ft$lib)[libs]
tt <- read.delim(file.path(d, "track_totals.tsv")); T <- setNames(tt$T_chr1_19_readable, sub("H2AK119ub", "", tt$track))[libs]
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
per_date <- function(v) sapply(unique(dates), function(dt) mean(log2(v[7:12][dates == dt])) - mean(log2(v[1:6][dates == dt])))
cat("Per-date log2 mut/ctrl of percentile-track totals (equal-track-total offset):\n"); print(round(per_date(T), 4))
# Offset of the percentile scale against a fragment-count (CPM) scale, measured on the same regions:
# per library, log2( sum_regions mean_coverage_pct * width / sum_regions counts_per_million ).
# (An earlier attempt divided track totals T by fragment counts; that double-normalizes depth because
#  the lab tracks are already RPKM, so it was withdrawn; see logs/fragment_limma_attempt1_invalid_offset_metric.log.)
for (set in c("me3late", "pcgenes")) {
  cm <- read.delim(file.path(d, paste0(set, "_fragment_counts.tsv.gz")), check.names = FALSE)
  rm <- read.delim(file.path(d, paste0(set, "_region_means.tsv.gz")), check.names = FALSE)
  key_c <- paste(cm$chrom, cm$start, cm$end); key_r <- paste(rm$chrom, rm$start, rm$end)
  rm <- rm[match(key_c, key_r), ]; stopifnot(!anyNA(rm$Ctrl1))
  integ <- sweep(as.matrix(rm[, libs]), 1, rm$end - rm$start, "*")
  cpm <- sweep(as.matrix(cm[, libs]), 2, N / 1e6, "/")
  a <- log2(colSums(integ) / colSums(cpm))
  cat(sprintf("%s: per-date log2 mut/ctrl of percentile signal per CPM:", set), round(per_date(2^a), 4),
      sprintf("; unpaired %.4f\n", mean(a[7:12]) - mean(a[1:6])))
}
run <- function(file, name) {
  r <- read.delim(file.path(d, file), check.names = FALSE)
  C <- as.matrix(r[, libs]); keep <- rowSums(C) > 0
  M <- sweep(C[keep, ], 2, N / 1e6, "/")
  Y <- log2(M); Y[!is.finite(Y)] <- NA
  des <- model.matrix(~0 + grp); colnames(des) <- levels(grp)
  fit <- eBayes(contrasts.fit(lmFit(Y, des), makeContrasts(mut - ctrl, levels = des)))
  top <- topTable(fit, number = Inf, sort.by = "none")
  fc <- log2(rowMeans(M[, 7:12]) / rowMeans(M[, 1:6])); s <- !is.na(top$adj.P.Val) & top$adj.P.Val < 0.05
  data.frame(set = name, scale = "fragment_count_per_million_unique_q30", n_tested = sum(!is.na(top$adj.P.Val)),
             down = sum(s & top$logFC < 0), up = sum(s & top$logFC > 0),
             down_1.5x = sum(s & fc <= -log2(1.5)), up_1.5x = sum(s & fc >= log2(1.5)),
             median_FC = median(fc, na.rm = TRUE), frac_FC_neg = mean(fc < 0, na.rm = TRUE),
             median_counts_ctrl = median(rowMeans(C[keep, 1:6])), rows_with_any_zero = sum(rowSums(C[keep, ] == 0) > 0))
}
R <- rbind(run("me3late_fragment_counts.tsv.gz", "me3late_autosomes"), run("pcgenes_fragment_counts.tsv.gz", "pcgenes_autosomes"))
print(R, row.names = FALSE)
write.table(R, file.path(d, "fragment_verify_calls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
