# research/investigations/ub_composition/lab_trace/code/region_limma.R
# Reimplementation (not the lab's notebook) of a limma volcano on region signal, for comparison
# of scales. For each region matrix (region_stats.py): drop regions with zero total, take
# log2(x + offset) with offset = 5th percentile of positive values on that scale, fit
# limma-trend with design ~ genotype (6 v 6, as in the Figure 1J/1M legends) and, separately,
# ~ date + genotype. Reports median logFC and the number of regions with adj.P < 0.05 by sign.
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
res <- args[1]
libs <- c(paste0("Ctrl", 1:6), paste0("Mut", 1:6))
date <- factor(rep(c("2023-09-27", "2024-01-03", "2024-07-25", "2024-07-25", "2025-05-14", "2025-05-14"), 2))
geno <- factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut"))
out <- list()
for (s in c("me3late", "me3ctrl", "pcgenes", "quietwin")) {
  for (sc in c("rnorm", "depth_all", "depth_q30u")) {
    d <- read.delim(file.path(res, sprintf("region_matrix_%s_%s.tsv.gz", s, sc)))
    x <- as.matrix(d[, libs])
    x <- x[rowSums(x) > 0, , drop = FALSE]
    off <- as.numeric(quantile(x[x > 0], 0.05))
    y <- log2(x + off)
    for (des in c("genotype", "date+genotype")) {
      design <- if (des == "genotype") model.matrix(~geno) else model.matrix(~date + geno)
      fit <- eBayes(lmFit(y, design), trend = TRUE)
      tt <- topTable(fit, coef = "genomut", number = Inf, sort.by = "none")
      out[[length(out) + 1]] <- data.frame(set = s, scale = sc, design = des, offset = off, n = nrow(tt),
        median_logFC = median(tt$logFC), mean_logFC = mean(tt$logFC), frac_neg = mean(tt$logFC < 0),
        sig_up = sum(tt$adj.P.Val < 0.05 & tt$logFC > 0), sig_down = sum(tt$adj.P.Val < 0.05 & tt$logFC < 0))
    }
  }
}
o <- do.call(rbind, out)
write.table(o, file.path(res, "region_limma.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(o, digits = 3)
cat("limma", as.character(packageVersion("limma")), "\n")
