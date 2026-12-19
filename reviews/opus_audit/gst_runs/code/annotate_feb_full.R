# research/reviews/opus_audit/gst_runs/code/annotate_feb_full.R
# Re-annotate all 202,650 Feb GST windows with the installed ChIPseeker 1.42.1 /
# TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0 / org.Mm.eg.db 3.20.0, so that the
# Feb and Aug runs can be compared with the same annotation version. Keeps the
# source row order (FDR-sorted), which the legacy nearest-peak tie rule uses.
# Output (scratch): feb_reannotated.tsv.gz
suppressPackageStartupMessages({library(ChIPseeker); library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db); library(GenomicRanges)})
scr <- "/data2/codex/work/scratch/opus_audit/gst_runs"
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "start\n")
feb <- read.delim("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", quote = "", stringsAsFactors = FALSE)
d <- feb[, c("seqnames", "start", "end", "width", "strand", "Conc", "Conc_mut", "Conc_ctrl", "Fold", "p.value", "FDR")]
gr <- GRanges(d$seqnames, IRanges(d$start, d$end)); mcols(gr) <- d[, 6:11]
a <- as.data.frame(suppressMessages(annotatePeak(gr, TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene, annoDb = "org.Mm.eg.db", verbose = FALSE)))
stopifnot(nrow(a) == nrow(d), all(a$start == d$start), all(as.character(a$seqnames) == d$seqnames))
cat("row order preserved; SYMBOL agreement with lab", mean((a$SYMBOL == feb$SYMBOL) %in% TRUE | (is.na(a$SYMBOL) & is.na(feb$SYMBOL))), "\n")
gz <- gzfile(file.path(scr, "feb_reannotated.tsv.gz"), "w"); write.table(a, gz, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); close(gz)
cat(format(Sys.time(), tz = "UTC", usetz = TRUE), "done\n")
