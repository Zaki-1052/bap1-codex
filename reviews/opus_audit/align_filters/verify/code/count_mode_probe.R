# research/reviews/opus_audit/align_filters/verify/code/count_mode_probe.R
# Verifier probe for runs whose counting mode the parity scan leaves "unclear": count two of the run's
# BAMs with real DiffBind over the run's own sites (taken from its *_normalized_counts.csv), with
# summits=TRUE (internal per-read counter) or summits=FALSE (summarizeOverlaps pairs), and report the
# fraction of sites where lab normalized / probe raw equals one constant per library (exact mode match).
# Usage: Rscript count_mode_probe.R NORM_CSV SUMMITS OUTPREFIX COL1=BAM1 COL2=BAM2
suppressMessages({library(DiffBind); library(GenomicRanges); library(BiocParallel)})
register(SerialParam())
a <- commandArgs(trailingOnly = TRUE)
nc <- read.csv(a[1], check.names = FALSE); sm <- as.logical(a[2]); outp <- a[3]
kv <- strsplit(a[4:length(a)], "=", fixed = TRUE)
bams <- setNames(sapply(kv, `[`, 2), sapply(kv, `[`, 1))
stamp <- function(...) cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S UTC]", tz = "UTC"), ..., "\n")
stamp("start", a[1], "summits", sm); for (n in names(bams)) stamp(n, bams[[n]])
stopifnot(all(names(bams) %in% names(nc)), all(file.exists(bams)))
cons <- GRanges(nc$seqnames, IRanges(nc$start, nc$end))
pk <- paste0(outp, "_sites.bed")
write.table(data.frame(as.character(seqnames(cons)), start(cons) - 1, end(cons)), pk, sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)
ss <- data.frame(SampleID = names(bams), Factor = "x", Condition = c("a", "b")[seq_along(bams)],
                 Replicate = seq_along(bams), bamReads = unname(bams), Peaks = pk, PeakCaller = "bed")
db <- suppressMessages(dba(sampleSheet = ss)); db$config$RunParallel <- FALSE
db <- dba.count(db, peaks = cons, summits = sm, filter = 0, bParallel = FALSE)
raw <- dba.peakset(db, bRetrieve = TRUE, score = DBA_SCORE_READS, DataType = DBA_DATA_FRAME)
lab <- nc[match(paste(raw[[1]], raw[[2]], raw[[3]]), paste(nc$seqnames, nc$start, nc$end)), ]
for (col in names(bams)) {
  x <- raw[[col]]; y <- lab[[col]]; ok <- !is.na(y) & x > 0 & y > 0
  r <- y[ok] / x[ok]; m <- median(r)
  stamp(sprintf("RESULT summits=%s %s: sites %d (matched %d, both>0 %d), exact-constant frac %.4f, within0.5%% %.4f, cor %.6f, libsizes %s",
                sm, col, nrow(raw), sum(!is.na(y)), sum(ok), mean(abs(r / m - 1) < 1e-6), mean(abs(r / m - 1) < 0.005),
                cor(x[ok], y[ok]), paste(db$class[DBA_READS, ], collapse = "/")))
}
stamp("end")
