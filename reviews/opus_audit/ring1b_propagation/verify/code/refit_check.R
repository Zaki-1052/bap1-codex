# research/reviews/opus_audit/ring1b_propagation/verify/code/refit_check.R
# Verifier check of RP3: DESeq2 (fitType "local", as DiffBind) on the verifier's own pysam fragment counts
# at the 17,175 lab 3rep RING1B peaks, with library-size factors (mapped reads) versus median-of-ratios (RLE).
# Count kinds: frag_all (duplicates kept, like DiffBind default) and frag_dedup.
# Usage: Rscript refit_check.R <scratch_dir> <out_tsv>
suppressPackageStartupMessages(library(DESeq2))
a <- commandArgs(trailingOnly = TRUE); sc <- a[1]; out <- a[2]
ls <- read.delim(file.path(sc, "libsizes.tsv"))
info <- data.frame(id = ls$library, cond = ifelse(grepl("mut", ls$library), "mut", "ctrl"),
                   pair = paste0("p", sub("\\D+", "", ls$library)), stringsAsFactors = FALSE)
info$prep <- ifelse(info$pair == "p4", "260430", "260810")
info$group <- ifelse(info$cond == "ctrl", "ctrl", ifelse(info$pair %in% c("p3", "p4"), "mutA", "mutB"))
res <- list()
for (kind in c("frag_all", "frag_dedup")) {
  m <- read.delim(file.path(sc, paste0("matrix_", kind, ".tsv")))
  cnt <- as.matrix(m[, info$id]); storage.mode(cnt) <- "integer"
  specs <- list(
    list("3rep_labelled", info$pair %in% c("p1", "p2", "p3"), ~cond, c("cond", "mut", "ctrl")),
    list("3rep_labelled_autosomes", info$pair %in% c("p1", "p2", "p3"), ~cond, c("cond", "mut", "ctrl")),
    list("all8_mut34_vs_mut12", rep(TRUE, 8), ~prep + group, c("group", "mutA", "mutB")),
    list("260810_mut3_vs_mut12", info$prep == "260810", ~group, c("group", "mutA", "mutB")))
  for (s in specs) for (norm in c("lib", "rle")) {
    sel <- s[[2]]; rows <- rep(TRUE, nrow(cnt))
    if (s[[1]] == "3rep_labelled_autosomes") rows <- !(m$seqnames %in% c("chrX", "chrY", "chrM"))
    ci <- info[sel, ]; for (v in c("cond", "group", "prep")) ci[[v]] <- factor(ci[[v]])
    ci$cond <- relevel(ci$cond, "ctrl"); if ("mutB" %in% levels(ci$group)) ci$group <- relevel(ci$group, "mutB")
    dds <- DESeqDataSetFromMatrix(cnt[rows, sel], ci, s[[3]])
    if (norm == "lib") { l <- ls$mapped_reads[sel]; sizeFactors(dds) <- l / exp(mean(log(l))) } else dds <- estimateSizeFactors(dds)
    sf <- sizeFactors(dds)
    dds <- DESeq(dds, quiet = TRUE, fitType = "local")
    r <- results(dds, contrast = s[[4]]); p <- ifelse(is.na(r$padj), 1, r$padj)
    res[[length(res) + 1]] <- data.frame(counts = kind, design = s[[1]], norm = norm, peaks = sum(rows),
      up = sum(p < .05 & r$log2FoldChange > 0), down = sum(p < .05 & r$log2FoldChange < 0),
      size_factors = paste(sprintf("%s=%.3f", names(sf), sf), collapse = ","))
    print(tail(res, 1)[[1]], row.names = FALSE)
  }
}
R <- do.call(rbind, res)
write.table(R, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(R[, 1:6], row.names = FALSE)
