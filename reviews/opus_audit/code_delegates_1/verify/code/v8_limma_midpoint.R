# research/reviews/opus_audit/code_delegates_1/verify/code/v8_limma_midpoint.R
# Verifier step V8b: limma-trend on midpoint-share region matrices, same specification as
# lab_trace region_limma.R (drop zero-total rows; log2(x + 5th percentile of positive values);
# ~genotype and ~date + genotype; BH adj.P < 0.05 by sign). Written independently.
suppressPackageStartupMessages(library(limma))
v <- "/data2/codex/work/scratch/opus_audit/code_delegates_1_verify/limma"
meta <- read.delim(file.path(v, "meta.tsv"))
geno <- factor(ifelse(grepl("Mut", meta$lib), "mut", "ctrl"), levels = c("ctrl", "mut"))
date <- factor(meta$date)
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
print(data.frame(meta, geno))
res <- list()
for (s in c("me3late", "me3ctrl", "pcgenes", "quietwin")) {
  x <- as.matrix(read.delim(file.path(v, paste0(s, ".tsv.gz"))))
  stopifnot(identical(colnames(x), meta$lib))
  x <- x[rowSums(x) > 0, , drop = FALSE]
  off <- as.numeric(quantile(x[x > 0], 0.05))
  y <- log2(x + off)
  for (des in c("genotype", "date+genotype")) {
    X <- if (des == "genotype") model.matrix(~geno) else model.matrix(~date + geno)
    tt <- topTable(eBayes(lmFit(y, X), trend = TRUE), coef = "genomut", number = Inf, sort.by = "none")
    res[[length(res) + 1]] <- data.frame(set = s, design = des, n = nrow(tt), median_logFC = median(tt$logFC),
      sig_up = sum(tt$adj.P.Val < 0.05 & tt$logFC > 0), sig_down = sum(tt$adj.P.Val < 0.05 & tt$logFC < 0))
  }
}
o <- do.call(rbind, res)
write.table(o, "/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v8_limma_midpoint.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(o, digits = 3)
cat("limma", as.character(packageVersion("limma")), "\n")
