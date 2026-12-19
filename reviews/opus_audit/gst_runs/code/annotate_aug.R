# research/reviews/opus_audit/gst_runs/code/annotate_aug.R
# Annotate the Aug MeCP2-GST DiffBind table the way the Feb table was annotated
# (ChIPseeker annotatePeak, TxDb.Mmusculus.UCSC.mm10.knownGene, org.Mm.eg.db,
# default tssRegion = c(-3000, 3000)). First gate: re-annotate the Feb
# coordinates and require agreement with the lab's SYMBOL, geneId,
# distanceToTSS and annotation columns. Then annotate all Aug regions.
# Outputs: results/annotation_gate.tsv; scratch aug_annotated.tsv.gz
# (same column layout as MeCP2_annotated.txt).
suppressPackageStartupMessages({
  library(ChIPseeker); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(org.Mm.eg.db); library(GenomicRanges)
})
here <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
scr <- "/data2/codex/work/scratch/opus_audit/gst_runs"
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "start\n")
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
anno <- function(d) {
  gr <- GRanges(d$seqnames, IRanges(d$start, d$end), strand = "*")
  mcols(gr) <- d[, setdiff(names(d), c("seqnames", "start", "end", "width", "strand")), drop = FALSE]
  a <- suppressMessages(annotatePeak(gr, TxDb = txdb, annoDb = "org.Mm.eg.db", verbose = FALSE))
  as.data.frame(a)
}
feb <- read.delim("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", quote = "", stringsAsFactors = FALSE)
set.seed(20261219)
i <- sort(sample(nrow(feb), 20000))
fs <- feb[i, c("seqnames", "start", "end", "width", "strand", "Conc", "Conc_mut", "Conc_ctrl", "Fold", "p.value", "FDR")]
fa <- anno(fs)
k1 <- paste(feb$seqnames[i], feb$start[i], feb$end[i]); k2 <- paste(fa$seqnames, fa$start, fa$end)
stopifnot(!anyDuplicated(k1))
fa <- fa[match(k1, k2), ]
ref <- feb[i, ]
gate <- data.frame(
  field = c("SYMBOL", "geneId", "distanceToTSS", "annotation", "transcriptId", "geneStart", "geneEnd"),
  n = length(i),
  agree = c(mean(fa$SYMBOL %in% NA & ref$SYMBOL %in% NA | (fa$SYMBOL == ref$SYMBOL) %in% TRUE),
            mean(as.character(fa$geneId) == as.character(ref$geneId), na.rm = TRUE),
            mean(fa$distanceToTSS == ref$distanceToTSS, na.rm = TRUE),
            mean(fa$annotation == ref$annotation, na.rm = TRUE),
            mean(fa$transcriptId == ref$transcriptId, na.rm = TRUE),
            mean(fa$geneStart == ref$geneStart, na.rm = TRUE),
            mean(fa$geneEnd == ref$geneEnd, na.rm = TRUE)))
print(gate)
write.table(gate, file.path(here, "results", "annotation_gate.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (any(gate$agree < 0.995)) {
  bad <- which(fa$SYMBOL != ref$SYMBOL | fa$distanceToTSS != ref$distanceToTSS)
  print(head(cbind(ref[bad, c("seqnames", "start", "end", "SYMBOL", "distanceToTSS", "annotation")],
                   new = fa[bad, c("SYMBOL", "distanceToTSS", "annotation")]), 20))
}
aug <- read.delim("/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt", stringsAsFactors = FALSE)
aa <- anno(aug)
stopifnot(nrow(aa) == nrow(aug))
names(aa)[names(aa) == "seqnames"] <- "seqnames"
gz <- gzfile(file.path(scr, "aug_annotated.tsv.gz"), "w")
write.table(aa, gz, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); close(gz)
cat("Aug annotated rows", nrow(aa), "with SYMBOL", sum(!is.na(aa$SYMBOL)), "\n")
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "done\n")
print(sessionInfo())
