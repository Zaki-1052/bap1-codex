# research/reviews/opus_audit/align_filters/code/diffbind_count_mode.R
# Which counting mode reproduces a lab DiffBind run? Count one BAM over the run's consensus sites
# exactly as pv.getCountsLowMem does (summarizeOverlaps, IntersectionNotEmpty, inter.feature=TRUE,
# ScanBamParam(mapqFilter=minQC)) with singleEnd TRUE (each mate counted as a read) or FALSE
# (pairs), and compare with the lab's normalized count column (exact = one constant ratio).
# Usage: Rscript diffbind_count_mode.R BAM NORMCOUNTS_CSV COLUMN SINGLE_END(TRUE|FALSE) MINQC OUT.tsv
suppressMessages({library(GenomicAlignments); library(Rsamtools); library(BiocParallel)})
register(SerialParam())
a <- commandArgs(trailingOnly = TRUE)
bam <- a[1]; ncf <- a[2]; col <- a[3]; se <- as.logical(a[4]); q <- as.numeric(a[5]); out <- a[6]
nc <- read.csv(ncf, check.names = FALSE)
gr <- GRanges(nc$seqnames, IRanges(nc$start, nc$end))
p <- ScanBamParam(flag = scanBamFlag(isDuplicate = NA), mapqFilter = q)
bfl <- BamFileList(BamFile(bam), yieldSize = 5e6)
cat("testPairedEndBam:", suppressMessages(testPairedEndBam(BamFile(bam))), "\n")
cnt <- as.numeric(assay(summarizeOverlaps(features = gr, reads = bfl, ignore.strand = TRUE, singleEnd = se,
                                          mode = "IntersectionNotEmpty", inter.feature = TRUE, fragments = FALSE, param = p)))
lib <- countBam(bfl, param = p)$records
if (!se) lib <- lib / 2
ok <- cnt > 0
r <- nc[[col]][ok] / cnt[ok]
cat(sprintf("%s singleEnd=%s minQC=%g: libsize=%.0f ratio median %.6f, frac within 1e-6 of median %.4f, cor %.6f\n",
            col, se, q, lib, median(r), mean(abs(r / median(r) - 1) < 1e-6), cor(nc[[col]], cnt)))
write.table(data.frame(site = seq_along(cnt), lab_norm = nc[[col]], count = cnt), out, sep = "\t", quote = FALSE, row.names = FALSE)
