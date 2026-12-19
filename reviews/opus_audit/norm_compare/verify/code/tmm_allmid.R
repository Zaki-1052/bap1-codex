# research/reviews/opus_audit/norm_compare/verify/code/tmm_allmid.R
# TMM on H3K27ac consensus peaks counted with ALL kept midpoints (unit's rule) vs readable midpoints only (mine).
suppressPackageStartupMessages(library(edgeR))
inp <- "/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in"
lib <- read.delim(file.path(inp, "H3K27ac_libs.tsv"), colClasses = c(unit = "character"))
for (f in c("H3K27ac_peaks_allmid.tsv.gz", "H3K27ac_peaks.tsv.gz")) {
  pk <- as.matrix(read.delim(gzfile(file.path(inp, f)), check.names = FALSE))[, lib$name]
  pk <- pk[rowSums(pk) > 0, ]
  a <- -log2(calcNormFactors(DGEList(counts = pk, lib.size = lib$N), method = "TMM")$samples$norm.factors)
  S <- sapply(split(seq_along(a), lib$unit), function(i) mean(a[i][lib$genotype[i] == "mut"]) - mean(a[i][lib$genotype[i] == "ctrl"]))
  cat(f, round(S, 4), "mean", round(mean(S), 4), "\n")
}
