# research/reviews/opus_audit/gst_young/verify/code/dedup_check.R
# GY1 sensitivity to PCR duplicates and MAPQ. Uses the AUDITOR's q30u matrices (MAPQ >= 30, exact-endpoint
# duplicates collapsed; written by gst_young/code/count.py but never analysed). Not an independent count.
# (1) aggregate lib-scale genotype effect at the 6,418 lab adult-up sites (share = set / aut_frag_q30u),
#     P13, adult 250917 and held-out runs; Welch interval; (2) DESeq2 (DiffBind settings) P13 5 v 5 and
#     adult 250917 5 v 5 calls on the adult regions with q30u library sizes.
suppressMessages({library(DESeq2); library(data.table)})
A <- "/data2/codex/research/reviews/opus_audit/gst_young"
RES <- "/data2/codex/research/reviews/opus_audit/gst_young/verify/results"
reg <- fread(file.path(A, "results/regions_adult.tsv.gz"))
M <- fread("/data2/codex/work/scratch/opus_audit/gst_young/counts_adult_q30u.tsv.gz")
stopifnot(all(M$rid == reg$rid))
lib <- fread(file.path(A, "results/library_table.tsv"), colClasses = list(character = "batch"))
lib[, grp := ifelse(stage == "adult", paste0("a", batch), stage)]
X <- as.matrix(M[, lib$track, with = FALSE]); storage.mode(X) <- "integer"
up <- reg$FDR < 0.05 & reg$Fold > 0
share <- log2(colSums(X[up, ]) / lib$aut_frag_q30u)
rows <- list()
for (g in c("a250917", "a250724", "a260404", "P13", "P12")) {
  c0 <- share[lib$grp == g & lib$genotype == "ctrl"]; m0 <- share[lib$grp == g & lib$genotype == "mut"]
  e <- mean(m0) - mean(c0); lo <- hi <- NA_real_
  if (length(c0) > 1 && length(m0) > 1) { t <- t.test(m0, c0); lo <- t$conf.int[1]; hi <- t$conf.int[2] }
  rows[[length(rows) + 1]] <- data.table(filter = "q30u (auditor counts)", site_set = "lab_up", n_sites = sum(up), run = g,
                                         effect = e, welch_lo = lo, welch_hi = hi)
}
E <- rbindlist(rows); print(E)
fwrite(E, file.path(RES, "dedup_effects.tsv"), sep = "\t")
calls <- list()
for (g in c("P13", "a250917")) {
  idx <- which(lib$grp == g)
  Xi <- X[, idx]; keep <- rowSums(Xi) > 0
  cd <- data.frame(row.names = lib$track[idx], cond = factor(lib$genotype[idx], levels = c("ctrl", "mut")))
  dds <- DESeqDataSetFromMatrix(Xi[keep, ], cd, ~cond)
  ls <- lib$aut_frag_q30u[idx]; sizeFactors(dds) <- ls / mean(ls)
  dds <- suppressMessages(estimateDispersions(dds, fitType = "local", quiet = TRUE)); dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, name = "cond_mut_vs_ctrl"); p <- r$padj; p[is.na(p)] <- 1
  calls[[g]] <- data.table(filter = "q30u (auditor counts)", design = paste(g, "5v5 ~cond"), calls = sum(p < 0.05),
                           up = sum(p < 0.05 & r$log2FoldChange > 0), down = sum(p < 0.05 & r$log2FoldChange < 0), min_padj = min(p))
  print(calls[[g]])
}
fwrite(rbindlist(calls), file.path(RES, "dedup_calls.tsv"), sep = "\t")
