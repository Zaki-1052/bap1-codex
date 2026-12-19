# research/reviews/opus_audit/align_filters/code/diffbind_mapq_default.R
# Question: which MAPQ threshold did the lab's DiffBind counts use? DiffBind 3.16 sets
# config$mapQCth <- 15 when unset (pv.check) and passes it to ScanBamParam(mapqFilter=) in the
# summarizeOverlaps path. Test empirically: count one adult MeCP2-GST BAM over the 36,804 lab
# consensus sites exactly as pv.getCountsLowMem does, with minQC 0 and 15, and compare with the
# lab's normalized count column (normalized = raw / size factor, so the right setting gives a
# constant ratio).
# Usage: Rscript diffbind_mapq_default.R BAM SAMPLE_COLUMN OUT.tsv [MAPQ list, default 0,15,30]
suppressMessages({library(GenomicAlignments); library(Rsamtools); library(BiocParallel)})
register(SerialParam())
a <- commandArgs(trailingOnly = TRUE)
bam <- a[1]; col <- a[2]; out <- a[3]
nc <- read.csv("/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_normalized_counts.csv", check.names = FALSE)
gr <- GRanges(nc$seqnames, IRanges(nc$start, nc$end))
res <- data.frame(row = seq_len(nrow(nc)), lab_norm = nc[[col]])
libs <- c()
qs <- if (length(a) >= 4) as.numeric(strsplit(a[4], ",")[[1]]) else c(0, 15, 30)
for (q in qs) {
  for (dupflag in c(NA)) {
    p <- ScanBamParam(flag = scanBamFlag(isDuplicate = dupflag), mapqFilter = q)
    bfl <- BamFileList(BamFile(bam), yieldSize = 5e6)
    cnt <- assay(summarizeOverlaps(features = gr, reads = bfl, ignore.strand = TRUE, singleEnd = FALSE,
                                   mode = "IntersectionNotEmpty", inter.feature = TRUE, fragments = FALSE, param = p))
    res[[paste0("q", q)]] <- as.numeric(cnt)
    libs[paste0("q", q)] <- countBam(bfl, param = p)$records / 2
    r <- res$lab_norm / pmax(res[[paste0("q", q)]], 1e-9)
    ok <- res[[paste0("q", q)]] > 0
    cat(sprintf("%s minQC=%d: libsize(pairs)=%.0f  ratio lab_norm/count: median %.6f, CV %.5f, frac within 1e-6 of median %.4f, cor %.6f\n",
                col, q, libs[paste0("q", q)], median(r[ok]), sd(r[ok]) / mean(r[ok]),
                mean(abs(r[ok] / median(r[ok]) - 1) < 1e-6), cor(res$lab_norm, res[[paste0("q", q)]])))
  }
}
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(setting = names(libs), libsize_pairs = libs), sub(".tsv$", "_libsize.tsv", out), sep = "\t", quote = FALSE, row.names = FALSE)
