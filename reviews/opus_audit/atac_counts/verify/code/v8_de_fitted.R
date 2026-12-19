# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v8_de_fitted.R
# AC5 impact under the lab's own effective scale: DESeq2 (DiffBind settings: fitType="local", Wald,
# BH) with the size factors fitted to the lab Conc columns (v7), on featureCounts reads (each mate)
# and on fragments (one per pair). Also reports the genotype offset implied by each scale.
# Run: conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript code/v8_de_fitted.R
suppressMessages({library(DESeq2); library(edgeR); library(data.table)})
V <- "/data2/codex/research/reviews/opus_audit/atac_counts/verify"
FULL <- "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt"
libs <- c(paste0("ATACctrl", 1:6), paste0("ATACmut", 1:6))
geno <- factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut"))
readfc <- function(f) { x <- fread(f, skip = 1); M <- as.matrix(x[, 7:18]); rownames(M) <- x$Geneid; colnames(M) <- libs; M }
R <- readfc(file.path(V, "results/fc_reads.txt.gz")); Fr <- readfc(file.path(V, "results/fc_frags.txt.gz"))
lab <- fread(FULL); stopifnot(identical(rownames(R), paste0("r", 0:(nrow(lab) - 1))))
sf <- fread(file.path(V, "results/v7_fitted_sizefactors.tsv")); stopifnot(identical(sf$library, libs))
idx <- fread(file.path(V, "results/idxstats_mapped.tsv"))
rip <- colSums(Fr)
scales <- list(fitted_to_lab = sf$s_fit_reads, idxstats_mapped = idx$mapped, reads_in_peaks = rip,
               TMM_peaks = idx$mapped * calcNormFactors(DGEList(Fr, lib.size = idx$mapped))$samples$norm.factors)
cat("Genotype offset implied by each scale, mean log2(size factor) mut - ctrl (positive = mutant libraries scaled down more):\n")
for (n in names(scales)) { v <- log2(scales[[n]] / mean(scales[[n]])); cat(sprintf("  %-16s %+.3f   per library: %s\n", n,
  mean(v[geno == "mut"]) - mean(v[geno == "ctrl"]), paste(sprintf("%+.2f", v), collapse = " "))) }
run <- function(M, s) {
  dds <- DESeqDataSetFromMatrix(M, data.frame(row.names = libs, geno = geno), ~geno)
  sizeFactors(dds) <- s / mean(s)
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  results(dds, contrast = c("geno", "mut", "ctrl")) }
labsig <- lab$FDR < 0.05; labup <- labsig & lab$Fold > 0
rows <- list()
for (cnt in c("reads", "frags")) for (sc in c("fitted_to_lab", "idxstats_mapped")) {
  M <- if (cnt == "reads") R else Fr
  r <- run(M, scales[[sc]]); s <- !is.na(r$padj) & r$padj < 0.05; lf <- r$log2FoldChange
  same <- sum(s & labsig & sign(lf) == sign(lab$Fold))
  ok <- !is.na(lf)
  rows[[length(rows) + 1]] <- data.table(counts = cnt, scale = sc, N = nrow(M), sig = sum(s), up = sum(s & lf > 0), down = sum(s & lf < 0),
    up_share = round(sum(s & lf > 0) / sum(s), 4), lab_sig = sum(labsig), both_same_sign = same, lab_only = sum(labsig & !s), new_only = sum(s & !labsig),
    r_padj_log10 = round(cor(log10(pmax(r$padj[ok], 1e-300)), log10(pmax(lab$FDR[ok], 1e-300))), 4))
}
res <- rbindlist(rows); print(res)
fwrite(res, file.path(V, "results/v8_de_fitted.tsv"), sep = "\t")
