# research/reviews/opus_audit/atac_counts/code/de.R
# Differential accessibility on recounted adult ATAC fragments under different normalizations.
# Test: DESeq2 Wald test as DiffBind 3.16 runs it (estimateDispersions fitType="local", results(), FDR<0.05),
# with only the size factors (and optionally a collection-date term) changed between variants.
# Run: conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript code/de.R <universe: fullpeak|summit>
suppressMessages({library(DESeq2); library(edgeR); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); U <- if (length(args)) args[1] else "fullpeak"
R <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "results"))
set.seed(1)
cnt <- fread(file.path(R, sprintf("counts_%s_q15.tsv.gz", U)))
uni <- fread(file.path(R, sprintf("universe_%s_autosomal.tsv.gz", U)))
stopifnot(identical(cnt$rid, uni$rid))
bins <- fread(file.path(R, "counts_bins10k_q15.tsv.gz"))
lib <- fread(file.path(R, "libsizes.tsv")); st <- fread(file.path(R, "library_stats.tsv"))
libs <- paste0("ATAC", rep(c("ctrl", "mut"), each = 6), 1:6)
stopifnot(identical(lib$library, libs), identical(st$library, libs))
M <- as.matrix(cnt[, ..libs]); rownames(M) <- cnt$rid
cd <- data.frame(row.names = libs, genotype = factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut")),
                 date = factor(rep(c("250310", "250310", "250310", "250731", "250731", "250731"), 2)))
# Size-factor variants (all rescaled to geometric mean 1; DESeq2 results do not depend on the overall scale)
gm <- function(x) x / exp(mean(log(x)))
B <- as.matrix(bins[, ..libs])
# background: all autosomal 10 kb bins with >=120 fragments summed over the 12 libraries (peaks included, csaw-style)
SF <- list(
  diffbind_full_library = gm(lib$reads_q15_all / 2),            # DiffBind default DBA_LIBSIZE_FULL: MAPQ>=15 reads in whole BAM / 2
  full_library_minus_chrM = gm((lib$reads_q15_all - lib$reads_q15_chrM) / 2),
  autosomal_fragments = gm(st$q15),                             # MAPQ>=15 proper autosomal fragments
  reads_in_peaks = gm(colSums(M)),                              # DiffBind DBA_LIBSIZE_PEAKREADS
  RLE_peaks = gm(estimateSizeFactorsForMatrix(M)),              # DESeq2 median-of-ratios on peak counts
  TMM_peaks = gm(colSums(M) * calcNormFactors(DGEList(M), method = "TMM")$samples$norm.factors),
  TMM_bins10k = { keep <- rowSums(B) >= 120; d <- DGEList(B[keep, ]); gm(colSums(B) * calcNormFactors(d, method = "TMM")$samples$norm.factors) }
)
run <- function(sf, design) {
  dds <- DESeqDataSetFromMatrix(M, cd, design)
  sizeFactors(dds) <- sf
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE)
  dds <- nbinomWaldTest(dds, quiet = TRUE)
  res <- results(dds, name = "genotype_mut_vs_ctrl")
  res
}
out <- list(); calls <- data.table(rid = cnt$rid)
lab_sig <- uni$FDR < 0.05; lab_dir <- sign(uni$Fold)
for (nm in names(SF)) for (des in c("~genotype", "~date+genotype")) {
  res <- run(SF[[nm]], as.formula(des))
  padj <- res$padj; padj[is.na(padj)] <- 1
  sig <- padj < 0.05; up <- sig & res$log2FoldChange > 0; dn <- sig & res$log2FoldChange < 0
  tag <- paste0(nm, ifelse(des == "~genotype", "", "+date"))
  calls[[paste0(tag, "_lfc")]] <- round(res$log2FoldChange, 4); calls[[paste0(tag, "_padj")]] <- signif(padj, 4)
  out[[tag]] <- data.table(universe = U, size_factors = nm, design = des, N = nrow(M),
    sig = sum(sig), up = sum(up), down = sum(dn), pct_up = round(100 * sum(up) / nrow(M), 2), pct_down = round(100 * sum(dn) / nrow(M), 2),
    up_share = round(sum(up) / max(1, sum(sig)), 3), median_lfc = round(median(res$log2FoldChange, na.rm = TRUE), 4),
    lab_sig = sum(lab_sig), both_sig_same_dir = sum(sig & lab_sig & sign(res$log2FoldChange) == lab_dir),
    lab_only = sum(lab_sig & !sig), new_only = sum(sig & !lab_sig),
    lab_up_lost = sum(lab_sig & lab_dir > 0 & !sig), lab_down_lost = sum(lab_sig & lab_dir < 0 & !sig),
    sf_mut_over_ctrl_log2 = round(mean(log2(SF[[nm]][7:12])) - mean(log2(SF[[nm]][1:6])), 4))
  cat(format(Sys.time(), "%H:%M:%S"), tag, "sig", sum(sig), "up", sum(up), "down", sum(dn), "\n")
}
o <- rbindlist(out)
fwrite(o, file.path(R, sprintf("de_summary_%s.tsv", U)), sep = "\t")
fwrite(calls, file.path(R, sprintf("de_calls_%s.tsv.gz", U)), sep = "\t")
sfm <- as.data.table(SF); sfm[, library := libs]
fwrite(sfm, file.path(R, sprintf("size_factors_%s.tsv", U)), sep = "\t")
# Calibration of the recount against the lab table: log2 mean normalized counts per group (DiffBind Conc_* use
# log2 of the mean of library-size-normalized counts) and the lab Fold.
nf <- t(t(M) / SF$diffbind_full_library)
conc_c <- log2(rowMeans(nf[, 1:6])); conc_m <- log2(rowMeans(nf[, 7:12]))
cal <- data.table(rid = cnt$rid, my_conc_ctrl = conc_c, my_conc_mut = conc_m, lab_conc_ctrl = uni$Conc_ctrl, lab_conc_mut = uni$Conc_mut, lab_fold = uni$Fold,
                  my_lfc_full = calls$diffbind_full_library_lfc)
ok <- is.finite(cal$my_conc_ctrl) & is.finite(cal$my_conc_mut)
cat("calibration Pearson r: conc_ctrl", cor(cal$my_conc_ctrl[ok], cal$lab_conc_ctrl[ok]), " conc_mut", cor(cal$my_conc_mut[ok], cal$lab_conc_mut[ok]),
    " (conc_mut-conc_ctrl) vs lab (Conc_mut-Conc_ctrl)", cor((cal$my_conc_mut - cal$my_conc_ctrl)[ok], (cal$lab_conc_mut - cal$lab_conc_ctrl)[ok]),
    " my DESeq2 lfc vs lab Fold", cor(cal$my_lfc_full, cal$lab_fold, use = "complete.obs"), "\n")
cat("median (my conc - lab conc): ctrl", median((cal$my_conc_ctrl - cal$lab_conc_ctrl)[ok]), " mut", median((cal$my_conc_mut - cal$lab_conc_mut)[ok]), "\n")
fwrite(cal, file.path(R, sprintf("calibration_%s.tsv.gz", U)), sep = "\t")
print(o)
writeLines(capture.output(sessionInfo()), file.path(R, "sessionInfo_de.txt"))
