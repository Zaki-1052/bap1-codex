# research/reviews/opus_audit/norm_compare/verify/code/csif_bins_verify.R
# ChIPseqSpikeInFree on MY ESC counts at 5 kb and 10 kb blocks (binSize passed to ParseReadCounts via do.call).
suppressPackageStartupMessages(library(parallel))
src <- "/data2/codex/work/scratch/opus_audit/norm_compare/ext/csif/src/ChIPseqSpikeInFree-master/R/ChIPseqSpikeInFree.R"
env <- new.env(); sys.source(src, envir = env)
inp <- "/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in"
scr <- "/data2/codex/work/scratch/opus_audit/norm_compare_verify/csif"
res <- "/data2/codex/research/reviews/opus_audit/norm_compare/verify/results"
rows <- list()
for (mark in c("H2AK119ub", "H3K27me3", "H3K36me2")) {
  lib <- read.delim(file.path(inp, paste0("csif_esc_", mark, "_libs.tsv")), colClasses = c(unit = "character"))
  for (k in c(5, 10)) {
    df <- read.delim(gzfile(file.path(inp, paste0("csif_esc_", mark, "_bin", k, "k.tsv.gz"))), check.names = FALSE)
    meta <- data.frame(ID = lib$name, ANTIBODY = mark, GROUP = lib$genotype, stringsAsFactors = FALSE)
    rownames(meta) <- meta$ID
    parsed <- do.call(env$ParseReadCounts, list(data = df, metaFile = meta, prefix = file.path(scr, paste0("esc_", mark, "_", k, "k")),
                                                binSize = k * 1000, ncores = 1))
    sf <- env$CalculateSF(data = parsed, metaFile = meta)
    slope <- setNames(as.numeric(sf$SLOPE), sf$ID)[lib$name]
    a <- log2(slope / max(slope))
    qc <- sf$QC[match(lib$name, sf$ID)]
    for (u in unique(lib$unit)) {
      i <- lib$unit == u
      rows[[length(rows) + 1]] <- data.frame(mark = mark, bin_kb = k, unit = u,
                                             S = mean(a[i & lib$genotype == "mut"]) - mean(a[i & lib$genotype == "ctrl"]),
                                             qc = paste(unique(qc[i]), collapse = ";"))
    }
  }
}
out <- do.call(rbind, rows); print(out)
write.table(out, file.path(res, "csif_bins_verify.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
