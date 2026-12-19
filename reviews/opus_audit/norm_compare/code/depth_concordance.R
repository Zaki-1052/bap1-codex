# research/reviews/opus_audit/norm_compare/code/depth_concordance.R
# Per-peak concordance of the depth-scale edgeR test (fragment midpoints, ~ genotype) with the lab's
# DiffBind full-peak labels (up / down / invariant) on the same autosomal peaks. Tests whether the lab's
# calls behave like a depth-scale analysis, beyond matching totals.
suppressPackageStartupMessages(library(edgeR))
unit <- "/data2/codex/research/reviews/opus_audit/norm_compare"
scr <- "/data2/codex/work/scratch/opus_audit/norm_compare"
A <- read.delim(file.path(unit, "results", "library_scales.tsv"), stringsAsFactors = FALSE, colClasses = c(unit = "character"))
rows <- list()
for (mark in c("H2AK119ub", "H3K27ac", "H3K27me3")) {
  a <- A[A$system == "adult" & A$mark == mark, ]
  pk <- as.matrix(read.delim(gzfile(file.path(scr, "matrices", paste0("adult_", mark, "_peaks.tsv.gz"))), check.names = FALSE))[, a$name]
  lab <- read.delim(file.path(scr, "counts", paste0("peaks_adult_", mark, ".tsv")), stringsAsFactors = FALSE)
  stopifnot(nrow(lab) == nrow(pk))
  geno <- factor(a$genotype, levels = c("ctrl", "mut"))
  keep <- filterByExpr(DGEList(counts = pk, lib.size = a$N), group = geno)
  y <- DGEList(counts = pk[keep, ], lib.size = a$N)
  design <- model.matrix(~ geno)
  y <- estimateDisp(y, design)
  tt <- topTags(glmQLFTest(glmQLFit(y, design), coef = 2), n = Inf, sort.by = "none")$table
  call <- ifelse(tt$FDR < 0.05 & tt$logFC > 0, "up", ifelse(tt$FDR < 0.05 & tt$logFC < 0, "down", "below_cutoff"))
  tab <- table(lab = lab$label[keep], edgeR_depth = call)
  print(mark); print(tab)
  df <- as.data.frame(tab)
  df$mark <- mark
  rows[[mark]] <- df
}
R <- do.call(rbind, rows)
write.table(R, file.path(unit, "results", "depth_vs_diffbind_labels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
