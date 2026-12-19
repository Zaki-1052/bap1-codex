# research/reviews/opus_audit/norm_compare/verify/code/r_extra.R
# Extra edgeR QL calls for H2AK119ub on my counts: lab rule on my fragment coverage (a = log2 N - log2 p99,
# results/n6_p99.tsv) and the IgG1 background bound q = 0.01 (results/per_library_background_scales.tsv).
suppressPackageStartupMessages(library(edgeR))
inp <- "/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in"
res <- "/data2/codex/research/reviews/opus_audit/norm_compare/verify/results"
lib <- read.delim(file.path(inp, "H2AK119ub_libs.tsv"), colClasses = c(unit = "character"))
pk <- as.matrix(read.delim(gzfile(file.path(inp, "H2AK119ub_peaks.tsv.gz")), check.names = FALSE))
p99 <- read.delim(file.path(res, "n6_p99.tsv"))
bg <- read.delim(file.path(res, "per_library_background_scales.tsv"))
bg <- bg[bg$mark == "H2AK119ub", ]
a_m2b <- log2(lib$N) - log2(p99$p99[match(lib$name, p99$name)])
a_m8 <- bg[["a_M8_IgG1_q0.01"]][match(lib$name, bg$name)]
stopifnot(!any(is.na(a_m2b)), !any(is.na(a_m8)))
geno <- factor(lib$genotype, levels = c("ctrl", "mut"))
keep <- filterByExpr(DGEList(counts = pk, lib.size = lib$N), group = geno)
pk <- pk[keep, ]
design <- model.matrix(~ geno)
calls <- function(a) {
  y <- estimateDisp(DGEList(counts = pk, lib.size = lib$N * 2^(-a)), design)
  tt <- topTags(glmQLFTest(glmQLFit(y, design), coef = 2), n = Inf, sort.by = "none")$table
  c(up = sum(tt$FDR < 0.05 & tt$logFC > 0), down = sum(tt$FDR < 0.05 & tt$logFC < 0))
}
out <- rbind(data.frame(mark = "H2AK119ub", scale = "lab_rule_fragments_M2b", n_tested = nrow(pk), t(calls(a_m2b))),
             data.frame(mark = "H2AK119ub", scale = "M8_IgG1_q0.01", n_tested = nrow(pk), t(calls(a_m8))))
print(out)
write.table(out, file.path(res, "r_calls_H2AK119ub_extra.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
