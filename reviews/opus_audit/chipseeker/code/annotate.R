# reviews/opus_audit/chipseeker/code/annotate.R
# Re-annotate every region set with ChIPseeker::annotatePeak (TxDb.Mmusculus.UCSC.mm10.knownGene, the
# database named in the manuscript Methods). Two promoter windows: +-1 kb (what the lab's workbook
# distanceToTSS values imply) and +-3 kb (ChIPseeker default). Coordinates are 1-based inclusive.
# Usage: Rscript annotate.R <regions.tsv.gz> <out.tsv.gz>
suppressPackageStartupMessages({
  library(ChIPseeker); library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(GenomicRanges); library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
cat("UTC start", format(Sys.time(), tz = "UTC"), "\n")
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
r <- fread(args[1])
r[, uid := .I]
keyset <- unique(r[, .(gen, label, geometry)])
res <- list()
for (k in seq_len(nrow(keyset))) {
  ks <- keyset[k]
  d <- r[gen == ks$gen & label == ks$label & geometry == ks$geometry]
  gr <- GRanges(d$chr, IRanges(d$start, d$end), uid = d$uid)
  for (tss in c(1000, 3000)) {
    a <- suppressMessages(annotatePeak(gr, tssRegion = c(-tss, tss), TxDb = txdb, verbose = FALSE))
    df <- as.data.frame(a)
    out <- data.table(uid = df$uid, tss = tss, annotation = df$annotation, distanceToTSS = df$distanceToTSS,
                      geneId = df$geneId)
    cat(sprintf("%s %s %s tss=%d in=%d annotated=%d\n", ks$gen, ks$label, ks$geometry, tss, length(gr), nrow(out)))
    res[[length(res) + 1]] <- out
  }
}
res <- rbindlist(res)
fwrite(res, args[2], sep = "\t")
cat("UTC end", format(Sys.time(), tz = "UTC"), "\n")
print(sessionInfo())
