# research/reviews/opus_audit/atac_counts/code/de_extra.R
# Extra checks on the full-peak universe (autosomal), ~genotype, DESeq2 as DiffBind runs it:
#  (a) library sizes as the lab run actually had them: ATAC_instance.csv points date-250310 samples at
#      samtools-sorted raw BAMs (sort_and_index.sh: unmapped and non-proper reads kept) and date-250731 samples at
#      step2's sorted/<base>.bam (samtools view -f 3 -F 4 -F 8, proper pairs). DiffBind counts MAPQ>=15 records / 2.
#  (b) the same with counts doubled, mimicking counting each mate separately (lab Conc is ~1.15 log2 above mine).
#  (c) proper-pair MAPQ>=15 library sizes for every sample.
#  (d) per-library offsets: median over peaks of log2(count/libsize) minus the peak's mean across libraries.
suppressMessages({library(DESeq2); library(data.table)})
R <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", "results"))
cnt <- fread(file.path(R, "counts_fullpeak_q15.tsv.gz")); uni <- fread(file.path(R, "universe_fullpeak_autosomal.tsv.gz"))
lib <- fread(file.path(R, "libsizes.tsv"))
libs <- paste0("ATAC", rep(c("ctrl", "mut"), each = 6), 1:6); stopifnot(identical(lib$library, libs))
M <- as.matrix(cnt[, ..libs])
date <- ifelse(substr(libs, nchar(libs), nchar(libs)) %in% c("1", "2", "3"), "250310", "250731")
gm <- function(x) x / exp(mean(log(x)))
as_run <- ifelse(date == "250310", lib$reads_q15_all, lib$reads_q15_proper_all) / 2
cd <- data.frame(row.names = libs, genotype = factor(rep(c("ctrl", "mut"), each = 6), levels = c("ctrl", "mut")))
lab_sig <- uni$FDR < .05; lab_dir <- sign(uni$Fold)
fit <- function(m, sf, tag) {
  dds <- DESeqDataSetFromMatrix(m, cd, ~genotype); sizeFactors(dds) <- sf
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, name = "genotype_mut_vs_ctrl"); p <- r$padj; p[is.na(p)] <- 1; s <- p < .05
  cat(format(Sys.time(), "%H:%M:%S"), tag, "\n")
  data.table(variant = tag, N = nrow(m), sig = sum(s), up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0),
             up_share = round(sum(s & r$log2FoldChange > 0) / sum(s), 3), median_lfc = round(median(r$log2FoldChange, na.rm = TRUE), 4),
             lab_sig = sum(lab_sig), recovered_same_sign = sum(s & lab_sig & sign(r$log2FoldChange) == lab_dir))
}
o <- rbindlist(list(
  fit(M, gm(as_run), "library size as run (250310 all q15 reads, 250731 proper-pair q15 reads)"),
  fit(2L * M, gm(as_run), "as run, counts doubled (each mate counted)"),
  fit(M, gm(lib$reads_q15_proper_all / 2), "proper-pair q15 library size, all samples")))
fwrite(o, file.path(R, "de_extra.tsv"), sep = "\t"); print(o)
# (d) per-library offsets on the full-library scale and on the RLE scale
lm <- log2(t(t(M + 0.5) / (lib$reads_q15_all / 2)))
off_full <- apply(lm - rowMeans(lm), 2, median)
rle <- estimateSizeFactorsForMatrix(M); lr <- log2(t(t(M + 0.5) / rle)); off_rle <- apply(lr - rowMeans(lr), 2, median)
po <- data.table(library = libs, date = date, offset_full_library = round(off_full, 4), offset_RLE = round(off_rle, 4),
                 chrM_share_q15 = round(lib$reads_q15_chrM / lib$reads_q15_all, 4))
fwrite(po, file.path(R, "per_library_offsets.tsv"), sep = "\t"); print(po)
print(po[, .(mean_offset_full = mean(offset_full_library)), by = .(date, genotype = ifelse(grepl("mut", library), "mut", "ctrl"))])
