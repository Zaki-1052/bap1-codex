# research/reviews/opus_audit/norm_compare/code/csif_bins.R
# ChIPseqSpikeInFree bin-size sensitivity. At ESC depth (~1.45 M fragments) one fragment in a 1 kb bin is
# 0.69 CPM, so the turning points of the cumulative curve sit on a coarse grid. Rerun ParseReadCounts +
# CalculateSF with 1, 5 and 10 kb bins (built from readable 1 kb bins; blocks with mean readable fraction
# >= 0.5). binSize is passed to ParseReadCounts, which rescales CPM to per-kb (CPMW).
# Output: results/csif_binsize.tsv with SLOPE, QC, TURNS and a = log2(SLOPE / max SLOPE) per library.
suppressPackageStartupMessages(library(parallel))
unit <- "/data2/codex/research/reviews/opus_audit/norm_compare"
mat <- "/data2/codex/work/scratch/opus_audit/norm_compare/matrices"
csif_src <- "/data2/codex/work/scratch/opus_audit/norm_compare/ext/csif/src/ChIPseqSpikeInFree-master/R/ChIPseqSpikeInFree.R"
outdir <- "/data2/codex/work/scratch/opus_audit/norm_compare/csif_bins"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
env <- new.env()
sys.source(csif_src, envir = env)

read_mat <- function(tag, res) {
  dims <- readLines(file.path(mat, paste0(tag, "_", res, ".dims")))
  d <- as.integer(strsplit(dims[1], "\t")[[1]])
  v <- readBin(file.path(mat, paste0(tag, "_", res, ".i32")), "integer", n = d[1] * d[2], size = 4, endian = "little")
  m <- matrix(v, nrow = d[2], ncol = d[1])
  colnames(m) <- dims[2:(d[1] + 1)]
  m
}

runs <- list(c("esc", "H2AK119ub", ""), c("esc", "H3K27me3", ""), c("esc", "H3K36me2", "_k36"),
             c("adult", "H2AK119ub", ""), c("adult", "H2AK119ub", "_ds1p45M_s1"))
rows <- list()
for (r in runs) {
  system <- r[1]; mark <- r[2]; suffix <- r[3]
  tag <- paste0(system, "_", mark, suffix)
  lc <- read.delim(file.path(unit, "results", paste0("library_counts", suffix, ".tsv")), stringsAsFactors = FALSE)
  sub <- lc[lc$system == system & lc$mark == mark, ]
  b1 <- read_mat(tag, "bin1k")[, sub$name, drop = FALSE]
  key1 <- read.delim(gzfile(file.path(mat, paste0(system, "_bins1k.tsv.gz"))))
  for (bs in c(1000, 5000, 10000)) {
    k <- bs / 1000
    # block index within chromosome
    blk <- ave(seq_len(nrow(key1)), key1$chrom, FUN = function(i) (seq_along(i) - 1) %/% k)
    g <- paste(key1$chrom, blk)
    gf <- factor(g, levels = unique(g))
    agg <- rowsum(b1, gf, reorder = FALSE)
    rfm <- as.vector(rowsum(key1$rf, gf, reorder = FALSE)) / as.vector(table(gf)[levels(gf)])
    df <- as.data.frame(agg[rfm >= 0.5, , drop = FALSE])
    meta <- data.frame(ID = sub$name, ANTIBODY = mark, GROUP = sub$genotype, stringsAsFactors = FALSE)
    rownames(meta) <- meta$ID
    prefix <- file.path(outdir, paste0(tag, "_bin", bs))
    # do.call passes evaluated values: a lazy `binSize = bs` promise is not visible on the cluster workers
    # (attempt 1 failed with "object 'bs' not found"; logs/csif_bins_attempt1_failed.log)
    parsed <- do.call(env$ParseReadCounts, list(data = df, metaFile = meta, prefix = prefix, binSize = bs, ncores = 1))
    sf <- env$CalculateSF(data = parsed, metaFile = meta)
    slope <- setNames(as.numeric(sf$SLOPE), sf$ID)[sub$name]
    rows[[length(rows) + 1]] <- data.frame(system = system, mark = mark, suffix = suffix, bin = bs, name = sub$name,
                                           unit = sub$unit, genotype = sub$genotype, SLOPE = slope,
                                           a = log2(slope / max(slope)), QC = sf$QC[match(sub$name, sf$ID)],
                                           TURNS = sf$TURNS[match(sub$name, sf$ID)], stringsAsFactors = FALSE)
    cat(tag, bs, "done\n")
  }
}
R <- do.call(rbind, rows)
write.table(R, file.path(unit, "results", "csif_binsize.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
