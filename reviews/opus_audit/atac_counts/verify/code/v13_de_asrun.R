# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v13_de_asrun.R
# AC5 sensitivity: DESeq2 as DiffBind runs it (sf = lib/mean(lib), fitType local, Wald, BH) on my
# featureCounts read and fragment matrices with several library-size definitions, including the
# auditor's inferred "as run" sizes (250310: all MAPQ>=15 reads; 250731: proper-pair MAPQ>=15 reads,
# from ../results/libsizes.tsv). Reports calls on all 75,867 regions and on the 74,435 autosomal ones.
# Run: conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript code/v13_de_asrun.R
suppressMessages({library(DESeq2); library(data.table)})
V <- "/data2/codex/research/reviews/opus_audit/atac_counts/verify"
FULL <- "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
libs <- c(paste0("ATACctrl", 1:6), paste0("ATACmut", 1:6))
geno <- factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut"))
readfc <- function(f) { x <- fread(f, skip = 1); M <- as.matrix(x[, 7:18]); rownames(M) <- x$Geneid; colnames(M) <- libs; M }
R <- readfc(file.path(V, "results/fc_reads.txt.gz")); Fr <- readfc(file.path(V, "results/fc_frags.txt.gz"))
lab <- fread(FULL); stopifnot(identical(rownames(R), paste0("r", 0:(nrow(lab) - 1))))
auto <- !(lab$Peak_Chr %in% c("chrX", "chrY"))
idx <- fread(file.path(V, "results/idxstats_mapped.tsv")); stopifnot(identical(idx$library, libs))
aud <- fread("/data2/codex/research/reviews/opus_audit/atac_counts/results/libsizes.tsv"); stopifnot(identical(aud$library, libs))
d250310 <- rep(c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE), 2)
scales <- list(idxstats_mapped = idx$mapped, q15_all = aud$reads_q15_all, q15_proper = aud$reads_q15_proper_all,
               as_run_guess = ifelse(d250310, aud$reads_q15_all, aud$reads_q15_proper_all))
run <- function(M, s) {
  dds <- DESeqDataSetFromMatrix(M, data.frame(row.names = libs, geno = geno), ~geno)
  sizeFactors(dds) <- s / mean(s)
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  results(dds, contrast = c("geno", "mut", "ctrl")) }
rows <- list()
for (sc in names(scales)) for (cnt in c("reads", "frags")) for (rs in c("all", "autosomal")) {
  keep <- if (rs == "all") rep(TRUE, nrow(lab)) else auto
  M <- (if (cnt == "reads") R else Fr)[keep, ]
  r <- run(M, scales[[sc]]); s <- !is.na(r$padj) & r$padj < 0.05; lf <- r$log2FoldChange
  ls <- lab$FDR[keep] < 0.05; lfo <- lab$Fold[keep]
  rows[[length(rows) + 1]] <- data.table(libsize = sc, counts = cnt, regions = rs, N = sum(keep), sig = sum(s),
    up = sum(s & lf > 0), down = sum(s & lf < 0), up_share = round(sum(s & lf > 0) / sum(s), 4), lab_sig = sum(ls),
    both_same_sign = sum(s & ls & sign(lf) == sign(lfo)), lab_only = sum(ls & !s), new_only = sum(s & !ls))
  cat(sprintf("%s %s %s: sig %d\n", sc, cnt, rs, sum(s)))
}
res <- rbindlist(rows)
res[, reads_over_frags := NA_real_]
for (sc in names(scales)) for (rs in c("all", "autosomal")) {
  a <- res[libsize == sc & regions == rs & counts == "reads", sig]; b <- res[libsize == sc & regions == rs & counts == "frags", sig]
  res[libsize == sc & regions == rs & counts == "reads", reads_over_frags := round(a / b, 4)] }
print(res)
fwrite(res, file.path(V, "results/v13_de_asrun.tsv"), sep = "\t")
