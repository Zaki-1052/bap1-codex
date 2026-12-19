# research/reviews/opus_audit/meth_result5/verify/code/export_tss.R
# Verifier for meth_result5. Exports the two TSS sets the lab uses
# (section 10: genes(txdb) start; section 63: promoters(txdb, 0, 1)) as plain
# 0-based BED so that all overlap and distance logic can be reimplemented
# independently in Python. Only TSS coordinates come from R.
# Usage: Rscript export_tss.R <out dir>
suppressPackageStartupMessages({
  library(GenomicFeatures)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
out <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(out))
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
g <- suppressMessages(genes(txdb))
gt <- resize(g, width = 1, fix = "start")
tt <- promoters(txdb, upstream = 0, downstream = 1)
w <- function(gr, f) {
  df <- data.frame(chr = as.character(seqnames(gr)), start0 = start(gr) - 1L,
                   end = end(gr), strand = as.character(strand(gr)))
  write.table(df, f, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(f, nrow(df), "\n")
}
w(gt, file.path(out, "gene_tss.bed"))
w(tt, file.path(out, "tx_tss.bed"))
cat("knownGene", as.character(packageVersion("TxDb.Mmusculus.UCSC.mm10.knownGene")), "\n")
