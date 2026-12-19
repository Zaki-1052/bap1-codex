# research/reviews/opus_audit/norm_compare/verify/code/csif_verify.R
# ChIPseqSpikeInFree (functions sourced from the unit's downloaded v1.2.6 GitHub source; not installed) applied to
# MY readable 1 kb counts (export_csif.py). a = log2(SLOPE / max SLOPE) = -log2(SF) without rounding
# (package README: effective library = N * SF; larger SF = less total mark).
suppressPackageStartupMessages(library(parallel))
src <- "/data2/codex/work/scratch/opus_audit/norm_compare/ext/csif/src/ChIPseqSpikeInFree-master/R/ChIPseqSpikeInFree.R"
env <- new.env()
sys.source(src, envir = env)
inp <- "/data2/codex/work/scratch/opus_audit/norm_compare_verify/r_in"
scr <- "/data2/codex/work/scratch/opus_audit/norm_compare_verify/csif"
dir.create(scr, showWarnings = FALSE)
res <- "/data2/codex/research/reviews/opus_audit/norm_compare/verify/results"
rows <- list()
for (set in c("esc_H2AK119ub", "esc_H3K27me3", "esc_H3K36me2", "adult_H2AK119ub")) {
  lib <- read.delim(file.path(inp, paste0("csif_", set, "_libs.tsv")), colClasses = c(unit = "character"))
  df <- read.delim(gzfile(file.path(inp, paste0("csif_", set, ".tsv.gz"))), check.names = FALSE)
  meta <- data.frame(ID = lib$name, ANTIBODY = set, GROUP = lib$genotype, stringsAsFactors = FALSE)
  rownames(meta) <- meta$ID
  parsed <- env$ParseReadCounts(data = df, metaFile = meta, prefix = file.path(scr, set), binSize = 1000, ncores = 2)
  sf <- env$CalculateSF(data = parsed, metaFile = meta)
  slope <- setNames(as.numeric(sf$SLOPE), sf$ID)[lib$name]
  a <- log2(slope / max(slope))
  qc <- sf$QC[match(lib$name, sf$ID)]
  for (u in unique(lib$unit)) {
    i <- lib$unit == u
    S <- mean(a[i & lib$genotype == "mut"]) - mean(a[i & lib$genotype == "ctrl"])
    rows[[length(rows) + 1]] <- data.frame(set = set, unit = u, S = S, qc = paste(unique(qc[i]), collapse = ";"))
  }
  print(data.frame(name = lib$name, a = a, qc = qc))
}
out <- do.call(rbind, rows)
print(out)
write.table(out, file.path(res, "csif_verify.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
