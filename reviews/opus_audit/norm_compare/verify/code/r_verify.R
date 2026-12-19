# research/reviews/opus_audit/norm_compare/verify/code/r_verify.R
# Independent edgeR checks for norm_compare (my own counts from count_v.py / export_v.py).
#  * TMM on consensus peaks (M3) and on all readable 10 kb bins (M4a): a = -log2(norm.factor), lib.size = N
#  * QL calls on the consensus peaks, design ~genotype, filterByExpr once with depth library sizes;
#    only lib.size = N * 2^(-a) changes. Scales: depth, lab tracks (my totals), lab tracks + 5 (centering check),
#    far-unmarked (my mask), uniform mutant offsets S = -1, +0.6.
# Usage: Rscript r_verify.R <mark>
suppressPackageStartupMessages(library(edgeR))
mark <- commandArgs(trailingOnly = TRUE)[1]
inp <- "/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in"
res <- "/data2/codex/research/reviews/opus_audit/norm_compare/verify/results"
lib <- read.delim(file.path(inp, paste0(mark, "_libs.tsv")), colClasses = c(unit = "character"))
pk <- as.matrix(read.delim(gzfile(file.path(inp, paste0(mark, "_peaks.tsv.gz"))), check.names = FALSE))
bn <- as.matrix(read.delim(gzfile(file.path(inp, paste0(mark, "_bins10k.tsv.gz"))), check.names = FALSE))
stopifnot(identical(colnames(pk), lib$name), identical(colnames(bn), lib$name))
geno <- factor(lib$genotype, levels = c("ctrl", "mut"))

offset_by_unit <- function(a) {
  sapply(split(seq_along(a), lib$unit), function(i) mean(a[i][lib$genotype[i] == "mut"]) - mean(a[i][lib$genotype[i] == "ctrl"]))
}
a_tmm_pk <- -log2(calcNormFactors(DGEList(counts = pk, lib.size = lib$N), method = "TMM")$samples$norm.factors)
a_tmm_bn <- -log2(calcNormFactors(DGEList(counts = bn, lib.size = lib$N), method = "TMM")$samples$norm.factors)
off <- rbind(data.frame(mark = mark, method = "M3_tmm_peaks", unit = names(offset_by_unit(a_tmm_pk)), S = offset_by_unit(a_tmm_pk)),
             data.frame(mark = mark, method = "M4a_tmm_bins10k", unit = names(offset_by_unit(a_tmm_bn)), S = offset_by_unit(a_tmm_bn)),
             data.frame(mark = mark, method = "M2a_lab_tracks_verify", unit = names(offset_by_unit(lib$a_M2a_tracks)), S = offset_by_unit(lib$a_M2a_tracks)),
             data.frame(mark = mark, method = "M6a_far_unmarked_verify", unit = names(offset_by_unit(lib$a_M6a)), S = offset_by_unit(lib$a_M6a)))
write.table(off, file.path(res, paste0("r_offsets_", mark, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
print(aggregate(S ~ method, off, mean))

keep <- filterByExpr(DGEList(counts = pk, lib.size = lib$N), group = geno)
pk <- pk[keep, ]
cat(mark, "peaks tested", nrow(pk), "of", length(keep), "\n")
design <- model.matrix(~ geno)
calls <- function(a) {
  y <- DGEList(counts = pk, lib.size = lib$N * 2^(-a))
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  tt <- topTags(glmQLFTest(fit, coef = 2), n = Inf, sort.by = "none")$table
  c(up = sum(tt$FDR < 0.05 & tt$logFC > 0), down = sum(tt$FDR < 0.05 & tt$logFC < 0))
}
mut <- as.numeric(lib$genotype == "mut")
scales <- list(depth = rep(0, nrow(lib)), lab_tracks = lib$a_M2a_tracks, lab_tracks_plus5 = lib$a_M2a_tracks + 5,
               far_unmarked = lib$a_M6a, uniform_S_minus1 = -1 * mut, uniform_S_plus0.6 = 0.6 * mut)
out <- do.call(rbind, lapply(names(scales), function(s) {
  r <- calls(scales[[s]])
  cat(s, r, "\n")
  data.frame(mark = mark, scale = s, n_tested = nrow(pk), up = r[["up"]], down = r[["down"]])
}))
write.table(out, file.path(res, paste0("r_calls_", mark, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")
