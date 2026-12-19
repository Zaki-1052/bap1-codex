# research/reviews/opus_audit/align_filters/code/diffbind_summits_mode.R
# Hypothesis (from pv.counts source): dba.count(summits=TRUE) -- used by DPA/diffbind.R and
# ap_ml_diffbind*.R -- sets bLowMem <- bRecentered (FALSE) on the first pass, so the counts come from
# DiffBind's internal read counter (each read counted, not pairs) instead of summarizeOverlaps;
# summits=FALSE (diffbind_summits_false.R) keeps summarizeOverlaps with paired-end detection.
# Test: real dba.count on two P12 H2AK119ub BAMs over the lab's 250823 consensus, summits TRUE and
# FALSE, serial; compare raw counts with the lab's normalized columns (exact = one constant ratio).
# Usage: Rscript diffbind_summits_mode.R OUT_PREFIX
suppressMessages({library(DiffBind); library(GenomicRanges)})
a <- commandArgs(trailingOnly = TRUE); outp <- a[1]
nc <- read.csv("/data2/rs_256/workdir/DPA/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_normalized_counts.csv", check.names = FALSE)
cons <- GRanges(nc$seqnames, IRanges(nc$start, nc$end))
bams <- c(ctrl3 = "/data2/rs_256/workdir/aligned.aug10/sorted/P12/index_25_early_ctrl_3_H2AK119ub_S41_L001_aligned_reads.bam",
          mut4  = "/data2/rs_256/workdir/aligned.aug10/sorted/P12/index_28_early_mut_4_H2AK119ub_S46_L001_aligned_reads.bam")
pk <- paste0(outp, "_consensus.bed")
write.table(data.frame(as.character(seqnames(cons)), start(cons) - 1, end(cons)), pk, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
ss <- data.frame(SampleID = names(bams), Factor = "H2AK119ub", Condition = c("ctrl", "mut"), Replicate = c(3, 4),
                 bamReads = bams, Peaks = pk, PeakCaller = "bed")
for (sm in c(TRUE, FALSE)) {
  t0 <- Sys.time()
  db <- suppressMessages(dba(sampleSheet = ss))
  db$config$RunParallel <- FALSE
  db <- dba.count(db, peaks = cons, summits = sm, filter = 0, bParallel = FALSE)
  raw <- dba.peakset(db, bRetrieve = TRUE, score = DBA_SCORE_READS, DataType = DBA_DATA_FRAME)
  key <- paste(raw[[1]], raw[[2]], raw[[3]])
  lab <- nc[match(key, paste(nc$seqnames, nc$start, nc$end)), ]
  for (col in names(bams)) {
    x <- raw[[col]]; y <- lab[[col]]; ok <- !is.na(y) & x > 0
    r <- y[ok] / x[ok]
    cat(sprintf("summits=%s %s: sites matched %d/%d, median lab/raw %.6f, frac within 1e-6 %.4f, within 0.5%% %.4f, cor %.6f, libsize(FRiP base) %s, %.0fs\n",
                sm, col, sum(!is.na(y)), nrow(raw), median(r), mean(abs(r / median(r) - 1) < 1e-6),
                mean(abs(r / median(r) - 1) < 0.005), cor(x[ok], y[ok]), paste(db$class[DBA_READS, ], collapse = "/"),
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  write.table(raw, paste0(outp, "_summits", sm, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
