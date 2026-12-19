# research/reviews/opus_audit/norm_compare/code/r_factors.R
# Methods computed in R (edgeR 4.4.0; ChIPseqSpikeInFree 1.2.6 functions sourced from the GitHub tarball,
# sha256 17027e23c7cd5d84accedf9b3fe994ca7b4c11231641651489869a0b3f1aa973):
#   M3   TMM on the fixed consensus peak set, lib.size = depth N (DiffBind DBA_NORM_TMM with full library)
#   M3r  TMM on consensus peaks with lib.size = reads in peaks (DiffBind DBA_LIBSIZE_PEAKREADS)
#   M4a  TMM on all readable 10 kb bins (csaw normFactors on large bins; csaw wraps calcNormFactors)
#   M4b  TMM on 10 kb bins free of any control peak and of DiffBind-tested H2AK119ub peaks
#   M7   ChIPseqSpikeInFree: ParseReadCounts + CalculateSF on readable 1 kb bins
# Output a = log2 scale relative to depth, so that normalized count = count / N * 2^a.
#   TMM: effective library = lib.size * nf  ->  a = log2(N / (lib.size * nf))
#   CSIF: effective library = N * SF, SF = max(SLOPE)/SLOPE  ->  a = -log2(SF) = log2(SLOPE) - const
# Usage: Rscript r_factors.R [suffix]
suppressPackageStartupMessages({library(edgeR); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
suffix <- if (length(args) >= 1) args[1] else ""
unit <- "/data2/codex/research/reviews/opus_audit/norm_compare"
mat <- "/data2/codex/work/scratch/opus_audit/norm_compare/matrices"
csif_src <- "/data2/codex/work/scratch/opus_audit/norm_compare/ext/csif/src/ChIPseqSpikeInFree-master/R/ChIPseqSpikeInFree.R"
csif_out <- "/data2/codex/work/scratch/opus_audit/norm_compare/csif"
dir.create(csif_out, showWarnings = FALSE, recursive = TRUE)
# source only the function definitions; the file has no top-level side effects beyond definitions
env <- new.env()
sys.source(csif_src, envir = env)

lc <- read.delim(file.path(unit, "results", paste0("library_counts", suffix, ".tsv")), stringsAsFactors = FALSE)

read_mat <- function(tag, res) {
  dims <- readLines(file.path(mat, paste0(tag, "_", res, ".dims")))
  d <- as.integer(strsplit(dims[1], "\t")[[1]])
  v <- readBin(file.path(mat, paste0(tag, "_", res, ".i32")), "integer", n = d[1] * d[2], size = 4, endian = "little")
  m <- matrix(v, nrow = d[2], ncol = d[1])
  colnames(m) <- dims[2:(d[1] + 1)]
  m
}

tmm_a <- function(counts, N, libsize = N) {
  nf <- calcNormFactors(DGEList(counts = counts, lib.size = libsize), method = "TMM")$samples$norm.factors
  log2(N / (libsize * nf))
}

out <- list()
for (key in unique(paste(lc$system, lc$mark, sep = "|"))) {
  sm <- strsplit(key, "|", fixed = TRUE)[[1]]
  system <- sm[1]; mark <- sm[2]
  if (mark == "input") next
  sub <- lc[lc$system == system & lc$mark == mark, ]
  tag <- paste0(system, "_", mark, suffix)
  N <- setNames(sub$N, sub$name)
  # M3 / M3r: consensus peaks
  pk <- as.matrix(read.delim(gzfile(file.path(mat, paste0(tag, "_peaks.tsv.gz"))), check.names = FALSE))
  pk <- pk[, sub$name]
  keep <- rowSums(pk) > 0
  a3 <- tmm_a(pk[keep, ], N)
  a3r <- tmm_a(pk[keep, ], N, libsize = colSums(pk))
  # M4: 10 kb bins
  b10 <- read_mat(tag, "bin10k")[, sub$name]
  key10 <- read.delim(gzfile(file.path(mat, paste0(system, "_bins10k.tsv.gz"))))
  stopifnot(nrow(key10) == nrow(b10))
  ok <- key10$rf >= 0.5 & rowSums(b10) > 0
  a4a <- tmm_a(b10[ok, ], N)
  okpf <- ok & (key10$peakfree %in% c("True", "TRUE"))  # pandas writes True/False
  a4b <- tmm_a(b10[okpf, ], N)
  # M7: ChIPseqSpikeInFree on readable 1 kb bins
  b1 <- read_mat(tag, "bin1k")[, sub$name]
  key1 <- read.delim(gzfile(file.path(mat, paste0(system, "_bins1k.tsv.gz"))))
  stopifnot(nrow(key1) == nrow(b1))
  keep1 <- key1$rf >= 0.5
  df <- as.data.frame(b1[keep1, ])
  meta <- data.frame(ID = sub$name, ANTIBODY = mark, GROUP = sub$genotype, stringsAsFactors = FALSE)
  rownames(meta) <- meta$ID
  prefix <- file.path(csif_out, tag)
  parsed <- env$ParseReadCounts(data = df, metaFile = meta, prefix = prefix, binSize = 1000, ncores = 2)
  sf <- env$CalculateSF(data = parsed, metaFile = meta)
  write.table(sf, paste0(prefix, "_SF.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  slope <- setNames(as.numeric(sf$SLOPE), sf$ID)[sub$name]
  a7 <- log2(slope / max(slope))   # = -log2(max/slope) = -log2(SF) without the 2-decimal rounding
  res <- data.frame(name = sub$name, system = system, mark = mark,
                    a_M3_tmm_peaks = a3, a_M3r_tmm_peaks_rip = a3r, a_M4a_tmm_bins10k = a4a,
                    a_M4b_tmm_bins10k_peakfree = a4b, a_M7_csif = a7,
                    csif_QC = sf$QC[match(sub$name, sf$ID)], csif_SF = sf$SF[match(sub$name, sf$ID)],
                    csif_TURNS = sf$TURNS[match(sub$name, sf$ID)],
                    n_peaks_used = sum(keep), n_bins10k = sum(ok), n_bins10k_peakfree = sum(okpf),
                    n_bins1k = sum(keep1), stringsAsFactors = FALSE)
  print(res[, c("name", "a_M3_tmm_peaks", "a_M4a_tmm_bins10k", "a_M4b_tmm_bins10k_peakfree", "a_M7_csif", "csif_QC")])
  out[[key]] <- res
}
R <- do.call(rbind, out)
write.table(R, file.path(unit, "results", paste0("r_factors", suffix, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")
sessionInfo()
