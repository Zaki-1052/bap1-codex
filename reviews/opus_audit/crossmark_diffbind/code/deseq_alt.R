# research/reviews/opus_audit/crossmark_diffbind/code/deseq_alt.R
# Added post hoc on advisor review: like-for-like DESeq2 arms (same fit as the DiffBind emulation)
# with bulk-chromatin references in place of full library size, so the 4H change in call numbers
# is not confounded with the DESeq2 -> edgeR switch.
#   D_quiet_*: size factors = quiet-bin fragments (class_shares_libraries.tsv) / mean
#   D_bg_*:    size factors = effective library from TMM on genome-wide 15 kb bins / mean
#   D_full_*:  full library (repeated here on the same MAPQ>=15 counts for a within-run baseline)
# Designs ~genotype and ~date + genotype. MAPQ>=15 counts. Output: results/deseq_alt_summary.tsv
suppressMessages({library(DESeq2); library(edgeR); library(data.table)})
here <- "/data2/codex/research/reviews/opus_audit/crossmark_diffbind"
res_dir <- file.path(here, "results"); dpa <- "/data2/rs_256/workdir/DPA"
scratch <- "/data2/codex/work/scratch/opus_audit/crossmark_diffbind"
autos <- paste0("chr", 1:19)
lib <- fread(file.path(res_dir, "library_sizes.tsv"))
q <- fread(file.path(res_dir, "class_shares_libraries.tsv"))
lib <- merge(lib, q[, .(sample, quiet)], by = "sample")
bins <- fread(file.path(scratch, "bins_15kb.tsv.gz"))
cnt <- list(inK27ac = fread(file.path(res_dir, "counts_inK27ac.tsv.gz")), inK27me3 = fread(file.path(res_dir, "counts_inK27me3.tsv.gz")))
an <- data.table(
  analysis = c("K27me3_inK27ac", "K27ac_inK27me3", "ATAC_inK27ac", "ATAC_inK27me3"),
  mark = c("H3K27me3", "H3K27ac", "ATAC", "ATAC"), peakset = c("inK27ac", "inK27me3", "inK27ac", "inK27me3"),
  table = c("in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt",
            "in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
            "in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt",
            "in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt"))
fit <- function(y, sf, cd, form) {
  dds <- DESeqDataSetFromMatrix(y, cd, form); sizeFactors(dds) <- sf
  dds <- nbinomWaldTest(estimateDispersions(dds, fitType = "local", quiet = TRUE), quiet = TRUE)
  r <- results(dds, contrast = c("genotype", "mut", "ctrl")); p <- r$padj; p[is.na(p)] <- 1
  c(up = sum(p < 0.05 & r$log2FoldChange > 0), down = sum(p < 0.05 & r$log2FoldChange < 0),
    median_logFC = round(median(r$log2FoldChange, na.rm = TRUE), 3))
}
out <- list()
for (a in seq_len(nrow(an))) {
  A <- an[a]
  lab <- fread(file.path(dpa, A$table))[seqnames %in% autos]; lab[, peak_id := paste0(seqnames, ":", start, "-", end)]
  L <- lib[mark == A$mark][order(genotype, date, sample)]
  cd <- data.frame(genotype = factor(L$genotype, levels = c("ctrl", "mut")), date = factor(L$date), row.names = L$sample)
  C <- cnt[[A$peakset]][match(lab$peak_id, peak_id)]; stopifnot(!anyNA(C$peak_id))
  y <- as.matrix(C[, L$sample, with = FALSE]); rownames(y) <- C$peak_id
  B <- as.matrix(bins[, L$sample, with = FALSE]); B <- B[rowSums(B) >= 20, ]
  eff_bg <- colSums(B) * calcNormFactors(DGEList(B, lib.size = colSums(B)), method = "TMM")$samples$norm.factors
  refs <- list(full = L$frag_autosomal_q15, quiet = L$quiet, bg = eff_bg)
  for (nm in names(refs)) for (fm in c("g", "dg")) {
    form <- if (fm == "g") ~genotype else ~date + genotype
    s <- fit(y, refs[[nm]] / mean(refs[[nm]]), cd, form)
    out[[length(out) + 1]] <- data.table(analysis = A$analysis, arm = paste0("D_", nm, "_", fm), up = s[["up"]], down = s[["down"]], median_logFC = s[["median_logFC"]])
  }
  message(A$analysis, " done")
}
O <- rbindlist(out); fwrite(O, file.path(res_dir, "deseq_alt_summary.tsv"), sep = "\t"); print(O)
cat("DESeq2", as.character(packageVersion("DESeq2")), "edgeR", as.character(packageVersion("edgeR")), "\n")
