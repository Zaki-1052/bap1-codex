# research/reviews/opus_audit/meth_result4/verify/code/v7_matched_info_pool.R
# R4-1 check under a pool-level model built from the lab extracts: limma-asin
# genotype q per feature (genes, shores, shelves; 5mC; autosomes), then call
# rates within deciles of log10(num_contexts * mean_coverage) pooled over all six
# autosomal contexts (decile boundaries from the archived BEDs, as in v1).
suppressMessages({library(limma)})
cat("start", format(Sys.time(), tz = "UTC"), "UTC\n")
RES <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results"
OUT <- "/data2/codex/research/reviews/opus_audit/meth_result4/verify/results"
meta <- read.delim("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv")
DM <- c(genes = "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818",
        shores = "gencode.vM25.mouse.cpg_shores.annotation/DMR_20260402_191531",
        shelves = "gencode.vM25.mouse.cpg_shelves.annotation/DMR_20260402_191227",
        promoters = "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045",
        islands = "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_191006",
        tss = "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302")
EX <- c(genes = "gencode.vM25.mouse.genes.annotation/Extract_20260402_190326",
        shores = "gencode.vM25.mouse.cpg_shores.annotation/Extract_20260402_190138",
        shelves = "gencode.vM25.mouse.cpg_shelves.annotation/Extract_20260402_185949")
auto <- as.character(1:19)
rd <- function(ctx) { b <- read.delim(Sys.glob(file.path(RES, DM[[ctx]], "DMR_mc_control__mutant_*.bed")), colClasses = c(Chromosome = "character"))
  b <- b[b$Chromosome %in% auto, ]; b$context <- ctx; b$info <- log10(b$num_contexts * b$mean_coverage); b$q_lab <- p.adjust(b$dmr_pvalue, "BH"); b }
B <- lapply(names(DM), rd); names(B) <- names(DM)
brk <- quantile(unlist(lapply(B, function(b) b$info)), 0:10 / 10)
res <- list()
for (ctx in names(EX)) {
  b <- B[[ctx]]; b <- b[!duplicated(paste(b$Chromosome, b$Start, b$End)), ]
  x <- read.delim(Sys.glob(file.path(RES, EX[[ctx]], "Extract_mc_regional-frac_*.tsv.gz")), check.names = FALSE, colClasses = c(Chromosome = "character"))
  x <- x[!duplicated(paste(x$Chromosome, x$Start, x$End)), ]
  cols <- grep("_num_mc_region_frac$", names(x), value = TRUE); m <- meta[match(sub("_num_mc_region_frac$", "", cols), meta$sample_id), ]
  Y <- as.matrix(x[match(paste(b$Chromosome, b$Start, b$End), paste(x$Chromosome, x$Start, x$End)), cols])
  stopifnot(!anyNA(Y))
  Y <- asin(sqrt(pmin(pmax(Y, 0), 1)))
  d <- cbind(1, G = ifelse(m$condition == "mutant", 1, -1), S = ifelse(m$sex == "male", 1, -1), B = ifelse(m$batch == 2, 1, -1))
  f <- eBayes(lmFit(Y, d), trend = log10(b$num_contexts), robust = TRUE)
  b$q_pool <- p.adjust(f$p.value[, "G"], "BH")
  b$dec <- cut(b$info, brk, include.lowest = TRUE, labels = FALSE)
  res[[ctx]] <- data.frame(dec = sort(unique(b$dec)),
                           n = as.vector(tapply(rep(1, nrow(b)), b$dec, sum)),
                           lab = as.vector(tapply(b$q_lab < 0.05, b$dec, sum)),
                           pool = as.vector(tapply(b$q_pool < 0.05, b$dec, sum)),
                           context = ctx)
}
r <- do.call(rbind, res)
r$lab_pct <- round(100 * r$lab / r$n, 1); r$pool_pct <- round(100 * r$pool / r$n, 1)
r <- r[order(r$dec, r$context), ]
print(r, row.names = FALSE)
write.table(r, file.path(OUT, "v7_matched_info_pool.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("end", format(Sys.time(), tz = "UTC"), "UTC\n")
