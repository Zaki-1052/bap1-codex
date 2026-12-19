# research/reviews/opus_audit/parmar_method/code/parmar_limma_scales.R
# Figure 1J / 1M style comparison (adult H2AK119ub, 6 control v 6 mutant) with
# the Parmar et al. 2025 statistic, reverse-engineered from its S3 Table
# (see reverse_engineer_parmar_limma.R and logs/reverse_engineer_3D_v2.log):
#   value  = length-scaled abundance (sum of computeMatrix scale-regions bins)
#   FC     = log2(mean mutant value / mean control value)      (plotted x-axis)
#   p      = limma lmFit on log2(value) (non-finite -> NA), design ~0+group,
#            contrast mutant - control, eBayes() without trend, BH adjustment
#   calls  = adj.P < 0.05 (and, as in Parmar's text, also |FC| >= log2(1.5))
#
# Scales compared (one multiplicative factor per library separates them, so
# only the factors differ between runs):
#   percentile : values from the lab's percentile-normalized ("rnorm") tracks
#   depth      : the same values divided by each track's total signal over
#                readable autosomal 50 bp bins (lab_trace factors.tsv column
#                rnorm_total_readable), i.e. equal-total / share scale
#   (optional) fragment q30u : 50 bp bin sums of unique MAPQ>=30 fragment
#                coverage per region (lab_trace region_sums_*_frag_q30u),
#                divided by each library's readable autosomal coverage
#
# Usage: Rscript parmar_limma_scales.R <sums.tsv.gz> <factors.tsv> <label> <outdir> [frag_sums.tsv.gz]

suppressPackageStartupMessages({ library(limma) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(4, 5))
sums_file <- args[1]; factors_file <- args[2]; label <- args[3]; outdir <- args[4]
frag_file <- if (length(args) == 5) args[5] else NA

libs <- c(paste0("Ctrl", 1:6), paste0("Mut", 1:6))
grp <- factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut"))
design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
cm <- makeContrasts(mut - ctrl, levels = design)
LFC15 <- log2(1.5)

fac <- read.delim(factors_file)
fac <- fac[match(libs, fac$lib), ]
stopifnot(identical(fac$lib, libs))
T_rnorm <- fac$rnorm_total_readable
T_frag <- fac$frag_q30u_cov_readable
# per-date offsets on the lab scale, recomputed as a check against lab_trace
dates <- fac$date
off <- sapply(split(seq_along(libs), dates), function(ix) {
  c_ <- ix[grp[ix] == "ctrl"]; m_ <- ix[grp[ix] == "mut"]
  mean(log2(T_rnorm[m_])) - mean(log2(T_rnorm[c_]))
})
cat("per-date log2 offset of total rnorm signal (mut - ctrl):", round(off, 3), "mean", round(mean(off), 3), "\n")
unpaired_shift <- mean(log2(T_rnorm[grp == "mut"])) - mean(log2(T_rnorm[grp == "ctrl"]))
cat("unpaired 6 v 6 shift (mean log2 T_mut - mean log2 T_ctrl):", round(unpaired_shift, 4), "\n")

run_scale <- function(x, scale_name) {
  stopifnot(identical(colnames(x), libs))
  lx <- log2(x); lx[!is.finite(lx)] <- NA
  fit <- eBayes(contrasts.fit(lmFit(lx, design), cm))
  tt <- topTable(fit, number = Inf, sort.by = "none")
  fc <- log2(rowMeans(x[, grp == "mut"]) / rowMeans(x[, grp == "ctrl"]))
  res <- data.frame(region = rownames(x), scale = scale_name, FC_ratio_of_means = fc,
                    limma_logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t,
                    P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val,
                    n_zero = rowSums(x <= 0), stringsAsFactors = FALSE)
  sig <- !is.na(res$adj.P.Val) & res$adj.P.Val < 0.05
  summ <- data.frame(
    regions = label, scale = scale_name, n_tested = sum(!is.na(res$adj.P.Val)),
    n_rows_with_zero = sum(res$n_zero > 0),
    down_adjP05 = sum(sig & res$FC_ratio_of_means < 0), up_adjP05 = sum(sig & res$FC_ratio_of_means > 0),
    down_adjP05_FC1.5 = sum(sig & res$FC_ratio_of_means <= -LFC15),
    up_adjP05_FC1.5 = sum(sig & res$FC_ratio_of_means >= LFC15),
    median_FC_ratio_of_means = median(res$FC_ratio_of_means, na.rm = TRUE),
    frac_FC_negative = mean(res$FC_ratio_of_means < 0, na.rm = TRUE),
    median_limma_logFC = median(res$limma_logFC, na.rm = TRUE),
    aggregate_log2_ratio_of_sums = log2(sum(x[, grp == "mut"]) / sum(x[, grp == "ctrl"])),
    prior_df = fit$df.prior[1], s2_prior = fit$s2.prior[1])
  list(res = res, summ = summ)
}

v <- read.delim(sums_file, check.names = FALSE)
stopifnot(all(paste0("H2AK119ub", libs) %in% colnames(v)))
key <- paste0(v$chrom, ":", v$start, "-", v$end)
x_pct <- as.matrix(v[, paste0("H2AK119ub", libs)]); colnames(x_pct) <- libs
rownames(x_pct) <- make.unique(key)
cat(label, ": regions after skipZeros:", nrow(x_pct), "; unique coordinates:", length(unique(key)), "\n")

# depth scale: divide by each track's readable autosomal total, rescale by the geometric mean
k_depth <- exp(mean(log(T_rnorm))) / T_rnorm
x_depth <- sweep(x_pct, 2, k_depth, "*")

out <- list(run_scale(x_pct, "percentile (lab tracks)"), run_scale(x_depth, "depth (equal track total)"))
# unique coordinates only (duplicate transcripts in the gene BED)
u <- !duplicated(key)
if (any(!u)) {
  out <- c(out, list(run_scale(x_pct[u, ], "percentile, unique coords"), run_scale(x_depth[u, ], "depth, unique coords")))
}
# autosomes only (chr1-19; added 20:45 UTC): like-for-like with the autosomal fragment
# sums and free of chrX/chrY dosage (sex is balanced 3F/3M per genotype, same-date pairs share sex)
auto <- v$chrom %in% paste0("chr", 1:19)
out <- c(out, list(run_scale(x_pct[auto, ], "percentile, chr1-19"), run_scale(x_depth[auto, ], "depth, chr1-19")))
if (!is.na(frag_file)) {
  f <- read.delim(frag_file, check.names = FALSE)
  xf <- as.matrix(f[, libs]); rownames(xf) <- make.unique(paste0(f$chrom, ":", f$start, "-", f$end))
  xf <- xf[rowSums(xf) > 0, ]
  k_frag <- exp(mean(log(T_frag))) / T_frag
  out <- c(out, list(run_scale(sweep(xf, 2, k_frag, "*"), "depth (fragment q30u, 50bp bin sums)")))
}
summ <- do.call(rbind, lapply(out, `[[`, "summ"))
res <- do.call(rbind, lapply(out, `[[`, "res"))
print(summ, digits = 4)
# the shift that separates the two scales, per region
d <- out[[2]]$res$limma_logFC - out[[1]]$res$limma_logFC
cat("limma logFC (depth - percentile): mean", round(mean(d, na.rm = TRUE), 4), "sd", signif(sd(d, na.rm = TRUE), 3),
    "; expected -unpaired_shift =", round(-unpaired_shift, 4), "\n")
d2 <- out[[2]]$res$FC_ratio_of_means - out[[1]]$res$FC_ratio_of_means
cat("ratio-of-means FC (depth - percentile): median", round(median(d2, na.rm = TRUE), 4), "range", round(range(d2, na.rm = TRUE), 4), "\n")

# Sweep (added 20:32 UTC): calls as a function of an assumed genome-wide mutant/control
# ratio of total H2AK119ub, applied as a uniform factor 2^c on the mutant columns of the
# depth (equal-total) scale. c = 0 is the depth scale; c = unpaired_shift (about -0.25)
# approximates the percentile scale (which also carries per-library variation).
sweep <- do.call(rbind, lapply(seq(-0.40, 0.60, by = 0.05), function(cc) {
  xs <- x_depth; xs[, grp == "mut"] <- xs[, grp == "mut"] * 2^cc
  r <- run_scale(xs, sprintf("depth x 2^%.2f on mutants", cc))$summ
  cbind(c_log2_mut_total_vs_depth = cc, r)
}))
print(sweep[, c("c_log2_mut_total_vs_depth", "down_adjP05", "up_adjP05", "down_adjP05_FC1.5", "up_adjP05_FC1.5", "median_FC_ratio_of_means", "frac_FC_negative")], digits = 3)
write.table(sweep, file.path(outdir, paste0(label, "_global_ratio_sweep.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summ, file.path(outdir, paste0(label, "_call_summary.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
gz <- gzfile(file.path(outdir, paste0(label, "_region_results.tsv.gz")), "w")
write.table(res, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
write.table(data.frame(lib = libs, date = dates, genotype = grp, T_rnorm_total_readable = T_rnorm,
                       depth_factor = k_depth, log2_depth_factor = log2(k_depth)),
            file.path(outdir, "scale_factors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sessionInfo()
