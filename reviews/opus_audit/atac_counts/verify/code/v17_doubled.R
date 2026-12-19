# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v17_doubled.R
# Does exact doubling of fragment counts behave like real read counting? DESeq2 as in v13, auditor's
# inferred as-run library sizes, my featureCounts fragment matrix x2, compared with my read matrix.
suppressMessages({library(DESeq2); library(data.table)})
V <- "/data2/codex/research/reviews/opus_audit/atac_counts/verify"
FULL <- "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
libs <- c(paste0("ATACctrl", 1:6), paste0("ATACmut", 1:6)); geno <- factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut"))
readfc <- function(f) { x <- fread(f, skip = 1); M <- as.matrix(x[, 7:18]); rownames(M) <- x$Geneid; colnames(M) <- libs; M }
R <- readfc(file.path(V, "results/fc_reads.txt.gz")); Fr <- readfc(file.path(V, "results/fc_frags.txt.gz"))
lab <- fread(FULL); auto <- !(lab$Peak_Chr %in% c("chrX", "chrY"))
aud <- fread("/data2/codex/research/reviews/opus_audit/atac_counts/results/libsizes.tsv"); stopifnot(identical(aud$library, libs))
s <- ifelse(rep(c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE), 2), aud$reads_q15_all, aud$reads_q15_proper_all)
cat("per-library total reads / total fragments:", paste(round(colSums(R) / colSums(Fr), 3), collapse = " "), "\n")
run <- function(M) { dds <- DESeqDataSetFromMatrix(M, data.frame(row.names = libs, geno = geno), ~geno); sizeFactors(dds) <- s / mean(s)
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, contrast = c("geno", "mut", "ctrl")); sum(!is.na(r$padj) & r$padj < 0.05) }
for (nm in c("fragments", "fragments x2", "reads")) {
  M <- switch(nm, "fragments" = Fr, "fragments x2" = 2 * Fr, "reads" = R)
  cat(sprintf("%-13s autosomal: %d calls; all regions: %d calls\n", nm, run(M[auto, ]), run(M))) }
