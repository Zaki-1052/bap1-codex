# research/reviews/opus_audit/norm_compare/code/r_calls.R
# Peak-level consequence of each normalization: edgeR quasi-likelihood test on the fixed adult consensus
# peak set (the lab's DiffBind full-peak population, up + down + invariant, autosomes). Only the effective
# library sizes change between methods:
#   lib.size = N * 2^(-a), norm.factors = 1   (a from results/library_scales.tsv)
# Peaks are filtered once (filterByExpr with depth library sizes) so every method tests the same peaks.
# Designs: ~ genotype (DiffBind-like, unpaired) and ~ date + genotype (date-blocked).
# Not a reproduction of the lab's DiffBind/DESeq2 run: counts are unique MAPQ>=30 fragment midpoints.
# Also sweeps a uniform genotype offset S (applied to mutant libraries on top of depth), ~ genotype design.
# One representative per method family (attempt 1, all variants and both systems, was too slow; see
# logs/r_calls_attempt1_stopped.log). Rows are appended to disk as each fit completes.
# Usage: Rscript r_calls.R <mark>   (H2AK119ub | H3K27ac | H3K27me3)
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
mark <- args[1]
unit <- "/data2/codex/research/reviews/opus_audit/norm_compare"
mat <- "/data2/codex/work/scratch/opus_audit/norm_compare/matrices"
A <- read.delim(file.path(unit, "results", "library_scales.tsv"), stringsAsFactors = FALSE,
                colClasses = c(unit = "character"))
methods <- c("M1_depth", "M2a_lab_tracks", "M2b_lab_rule_fragments", "M3_tmm_peaks", "M4a_tmm_bins10k",
             "M4b_tmm_bins10k_peakfree", "M5_median_ratio_bins10k", "M6a_unmarked_far100", "M7_csif",
             "M8_bound_IgG1_q0.01", "M9a_invariant_heldout")
out_calls <- file.path(unit, "results", paste0("peak_calls_", mark, ".tsv"))
out_sweep <- file.path(unit, "results", paste0("peak_calls_offset_sweep_", mark, ".tsv"))
# overwrite each output on its first write in this run, append afterwards (no file deletion)
started <- c()
append_row <- function(df, path) {
  first <- !(path %in% started)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = first, append = !first)
  started <<- unique(c(started, path))
}

fit_calls <- function(y_counts, libsize, geno, unitf, design_name) {
  y <- DGEList(counts = y_counts, lib.size = libsize)
  design <- if (design_name == "genotype") model.matrix(~ geno) else model.matrix(~ unitf + geno)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  res <- glmQLFTest(fit, coef = ncol(design))
  tt <- topTags(res, n = Inf, sort.by = "none")$table
  c(up = sum(tt$FDR < 0.05 & tt$logFC > 0), down = sum(tt$FDR < 0.05 & tt$logFC < 0),
    median_logFC = median(tt$logFC))
}

a <- A[A$system == "adult" & A$mark == mark, ]
pk <- as.matrix(read.delim(gzfile(file.path(mat, paste0("adult_", mark, "_peaks.tsv.gz"))), check.names = FALSE))[, a$name]
geno <- factor(a$genotype, levels = c("ctrl", "mut"))
unitf <- factor(a$unit)
keep <- filterByExpr(DGEList(counts = pk, lib.size = a$N), group = geno)
pk <- pk[keep, ]
cat(mark, ": peaks tested", nrow(pk), "of", length(keep), "\n")
for (m in methods) {
  av <- a[[m]]
  if (any(is.na(av))) { cat("skip", m, "(missing scale)\n"); next }
  for (dn in c("genotype", "unit_genotype")) {
    t0 <- Sys.time()
    r <- fit_calls(pk, a$N * 2^(-av), geno, unitf, dn)
    append_row(data.frame(system = "adult", mark = mark, method = m, design = dn, n_tested = nrow(pk),
                          up = r[["up"]], down = r[["down"]], median_logFC = r[["median_logFC"]]), out_calls)
    cat(m, dn, r[["up"]], r[["down"]], format(Sys.time() - t0), "\n")
  }
}
for (S in seq(-1, 1, by = 0.2)) {
  av <- ifelse(a$genotype == "mut", S, 0)
  r <- fit_calls(pk, a$N * 2^(-av), geno, unitf, "genotype")
  append_row(data.frame(system = "adult", mark = mark, S = S, n_tested = nrow(pk), up = r[["up"]], down = r[["down"]]), out_sweep)
  cat("sweep", S, r[["up"]], r[["down"]], "\n")
}
cat("edgeR", as.character(packageVersion("edgeR")), "\n")
