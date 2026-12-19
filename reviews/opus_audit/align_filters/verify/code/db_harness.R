# research/reviews/opus_audit/align_filters/verify/code/db_harness.R
# Independent verifier harness (align_filters/verify). Runs real DiffBind 3.16 exactly as the lab's
# DPA/diffbind.R does (dba -> dba.count -> dba.contrast(DBA_CONDITION, minMembers=2) -> dba.analyze ->
# dba.report(th=1)), with optional changes to ONE setting at a time:
#   summits   TRUE (lab diffbind.R) or FALSE (count read pairs with summarizeOverlaps)
#   mapq      mapQCth passed to dba.count (DiffBind default 15)
#   bamdir    optional directory holding replacement BAMs with the same basenames (e.g. deduplicated)
# Writes <out>_report.tsv.gz, <out>_norm.txt and prints call counts (FDR<0.05, by Fold sign).
# Usage: Rscript db_harness.R SHEET SUMMITS MAPQ OUTPREFIX [BAMDIR]
suppressMessages({library(DiffBind); library(BiocParallel)})
register(SerialParam())
a <- commandArgs(trailingOnly = TRUE)
sheet <- a[1]; sm <- as.logical(a[2]); mq <- as.integer(a[3]); outp <- a[4]
bamdir <- if (length(a) >= 5) a[5] else NA
stamp <- function(...) cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S UTC]", tz = "UTC"), ..., "\n")
stamp("start sheet", sheet, "summits", sm, "mapQCth", mq, "bamdir", bamdir)
ss <- read.csv(sheet, check.names = FALSE, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
stopifnot(all(c("SampleID", "Condition", "bamReads", "Peaks") %in% names(ss)))
if (!is.na(bamdir)) {
  newb <- file.path(bamdir, basename(ss$bamReads))
  stopifnot(all(file.exists(newb)))
  ss$bamReads <- newb
}
for (b in ss$bamReads) stamp("bam", b)
db <- dba(sampleSheet = ss)
db$config$RunParallel <- FALSE
t0 <- Sys.time()
db <- dba.count(db, summits = sm, mapQCth = mq, bParallel = FALSE)
stamp("counted in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min; library sizes:",
      paste(db$class[DBA_ID, ], db$class[DBA_READS, ], sep = "=", collapse = " "))
db <- dba.contrast(db, categories = DBA_CONDITION, minMembers = 2)
db <- dba.analyze(db, bParallel = FALSE)
nrm <- dba.normalize(db, bRetrieve = TRUE)
capture.output(str(nrm), file = paste0(outp, "_norm.txt"))
rep <- as.data.frame(dba.report(db, contrast = 1, th = 1))
gz <- gzfile(paste0(outp, "_report.tsv.gz"), "w")
write.table(rep, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
raw <- dba.peakset(db, bRetrieve = TRUE, score = DBA_SCORE_READS, DataType = DBA_DATA_FRAME)
gz <- gzfile(paste0(outp, "_raw_counts.tsv.gz"), "w")
write.table(raw, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
sig <- rep$FDR < 0.05
stamp(sprintf("RESULT %s: rows %d, calls %d (up %d, down %d)", outp, nrow(rep), sum(sig),
              sum(sig & rep$Fold > 0), sum(sig & rep$Fold < 0)))
stamp("contrast:", paste(capture.output(print(dba.show(db, bContrasts = TRUE))), collapse = " | "))
print(sessionInfo())
