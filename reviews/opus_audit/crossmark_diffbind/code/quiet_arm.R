# research/reviews/opus_audit/crossmark_diffbind/code/quiet_arm.R
# Added after seeing class_shares.tsv (post hoc): a quiet-chromatin-referenced arm.
# lib.size = MAPQ>=15 fragment midpoints in 15 kb bins that lie >= 15 kb from any peak of either
# control peak set (class_shares.py, column "quiet"); norm.factors = 1; edgeR QL; ~genotype and
# ~date + genotype. Assumes quiet chromatin carries the same amount of each mark per nucleus in both
# genotypes (an assumption, not a measurement). Uses MAPQ>=15 peak counts (bins are MAPQ>=15).
# Output: results/quiet_arm_summary.tsv
suppressMessages({library(edgeR); library(data.table)})
here <- "/data2/codex/research/reviews/opus_audit/crossmark_diffbind"
res_dir <- file.path(here, "results"); dpa <- "/data2/rs_256/workdir/DPA"
autos <- paste0("chr", 1:19)
lib <- fread(file.path(res_dir, "library_sizes.tsv"))
q <- fread(file.path(res_dir, "class_shares_libraries.tsv"))
lib <- merge(lib, q[, .(sample, quiet)], by = "sample")
cnt <- list(inK27ac = fread(file.path(res_dir, "counts_inK27ac.tsv.gz")), inK27me3 = fread(file.path(res_dir, "counts_inK27me3.tsv.gz")))
an <- data.table(
  analysis = c("K27me3_inK27ac", "K27ac_inK27me3", "ATAC_inK27ac", "ATAC_inK27me3", "K27ac_inK27ac", "K27me3_inK27me3"),
  mark = c("H3K27me3", "H3K27ac", "ATAC", "ATAC", "H3K27ac", "H3K27me3"),
  peakset = c("inK27ac", "inK27me3", "inK27ac", "inK27me3", "inK27ac", "inK27me3"),
  table = c("in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt",
            "in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
            "in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt",
            "in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt",
            "in_K27ac/K27ac_inK27ac_Bap1_adult/K27ac_inK27ac_Bap1_adult_diffbind_results.txt",
            "in_K27me3/K27me3_inK27me3_Bap1_adult/K27me3_inK27me3_Bap1_adult_diffbind_results.txt"))
out <- list()
for (a in seq_len(nrow(an))) {
  A <- an[a]
  lab <- fread(file.path(dpa, A$table))[seqnames %in% autos]
  lab[, peak_id := paste0(seqnames, ":", start, "-", end)]
  L <- lib[mark == A$mark][order(genotype, date, sample)]
  cd <- data.frame(genotype = factor(L$genotype, levels = c("ctrl", "mut")), date = factor(L$date))
  C <- cnt[[A$peakset]][match(lab$peak_id, peak_id)]
  stopifnot(!anyNA(C$peak_id))
  y <- as.matrix(C[, L$sample, with = FALSE])
  for (form in list(~genotype, ~date + genotype)) {
    X <- model.matrix(form, cd)
    d <- estimateDisp(DGEList(y, lib.size = L$quiet), X)
    t <- topTags(glmQLFTest(glmQLFit(d, X, robust = TRUE), coef = "genotypemut"), n = Inf, sort.by = "none")$table
    up <- t$FDR < 0.05 & t$logFC > 0; dn <- t$FDR < 0.05 & t$logFC < 0
    off <- mean(log2(L$quiet / L$frag_autosomal_q15)[cd$genotype == "mut"]) - mean(log2(L$quiet / L$frag_autosomal_q15)[cd$genotype == "ctrl"])
    out[[length(out) + 1]] <- data.table(analysis = A$analysis, arm = paste0("E_quiet_", ifelse(length(all.vars(form)) == 1, "g", "dg")),
      n_tested = nrow(y), up = sum(up), down = sum(dn), median_logFC = round(median(t$logFC), 3),
      frac_logFC_pos = round(mean(t$logFC > 0), 3), norm_offset_vs_full = round(off, 3))
  }
}
O <- rbindlist(out); fwrite(O, file.path(res_dir, "quiet_arm_summary.tsv"), sep = "\t"); print(O)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")
