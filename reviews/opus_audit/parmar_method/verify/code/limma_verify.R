# research/reviews/opus_audit/parmar_method/verify/code/limma_verify.R
# Independent re-implementation (written without reading the unit's parmar_limma_scales.R) of the
# Parmar-style statistic on adult H2AK119ub region signal: limma lmFit(~0+genotype) + contrast
# mut-ctrl + eBayes (no trend) + BH on log2(x) with non-finite -> NA. FC for the 1.5x filter is
# log2(mean mut / mean ctrl) as reported by the unit (Parmar's plotted FC).
# Inputs: region means from region_means.py (mean coverage, not computeMatrix sums), track totals.
# Usage: Rscript limma_verify.R <region_means.tsv.gz> <track_totals.tsv> <label> <out_dir>
suppressPackageStartupMessages(library(limma))
args <- commandArgs(TRUE)
reg <- read.delim(args[1], check.names = FALSE)
tot <- read.delim(args[2])
lab <- args[3]; out <- args[4]
libs <- c(paste0("Ctrl", 1:6), paste0("Mut", 1:6))
grp <- factor(rep(c("ctrl", "mut"), each = 6))
X <- as.matrix(reg[, libs])
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
cat("rows in BED:", nrow(X), "; rows with track data:", sum(!is.na(X[, 1])), "\n")
keep <- !is.na(X[, 1]) & rowSums(X > 0, na.rm = TRUE) > 0   # non-zero in at least one library
cat("rows kept (non-zero in >=1 library):", sum(keep), "\n")
autos <- reg$chrom %in% paste0("chr", 1:19)

T_read <- setNames(tot$T_chr1_19_readable, sub("H2AK119ub", "", tot$track))[libs]
T_all  <- setNames(tot$T_chr1_19_all, sub("H2AK119ub", "", tot$track))[libs]
off_read <- mean(log2(T_read[7:12])) - mean(log2(T_read[1:6]))
off_all  <- mean(log2(T_all[7:12])) - mean(log2(T_all[1:6]))
cat(sprintf("unpaired log2 offset (mean log2 T_mut - mean log2 T_ctrl): readable %.4f, all chr1-19 %.4f\n", off_read, off_all))

run <- function(M, name, rows) {
  Y <- log2(M[rows, , drop = FALSE]); Y[!is.finite(Y)] <- NA
  d <- model.matrix(~0 + grp); colnames(d) <- levels(grp)
  fit <- eBayes(contrasts.fit(lmFit(Y, d), makeContrasts(mut - ctrl, levels = d)))
  tt <- topTable(fit, number = Inf, sort.by = "none", adjust.method = "BH")
  fc <- log2(rowMeans(M[rows, 7:12, drop = FALSE]) / rowMeans(M[rows, 1:6, drop = FALSE]))
  sig <- !is.na(tt$adj.P.Val) & tt$adj.P.Val < 0.05
  data.frame(set = lab, scale = name, n_tested = sum(!is.na(tt$adj.P.Val)),
             down = sum(sig & tt$logFC < 0), up = sum(sig & tt$logFC > 0),
             down_1.5x = sum(sig & fc <= -log2(1.5)), up_1.5x = sum(sig & fc >= log2(1.5)),
             median_FC = median(fc, na.rm = TRUE), frac_FC_neg = mean(fc < 0, na.rm = TRUE),
             median_limma_logFC = median(tt$logFC, na.rm = TRUE),
             log2_ratio_summed = log2(sum(M[rows, 7:12]) / sum(M[rows, 1:6])),
             stringsAsFactors = FALSE)
}

res <- list()
scales <- list(
  percentile = X,
  depth_readable = sweep(X, 2, T_read / mean(T_read), "/"),
  depth_all_chr1_19 = sweep(X, 2, T_all / mean(T_all), "/"))
for (s in names(scales)) {
  res[[length(res) + 1]] <- run(scales[[s]], s, keep)
  res[[length(res) + 1]] <- run(scales[[s]], paste0(s, "_autosomes"), keep & autos)
}
# global-ratio sweep around the crossover (mutant columns of the depth_readable scale times 2^c)
for (cc in c(-0.25, 0.05, 0.10, 0.15, 0.20, 0.25)) {
  M <- scales$depth_readable; M[, 7:12] <- M[, 7:12] * 2^cc
  res[[length(res) + 1]] <- run(M, sprintf("depth_readable_c%+.2f", cc), keep)
}
R <- do.call(rbind, res)
print(R, row.names = FALSE)
write.table(R, file.path(out, paste0(lab, "_verify_calls.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("limma", as.character(packageVersion("limma")), R.version.string, "\n")
