# research/reviews/opus_audit/ring1b_propagation/code/diffbind_recall.R
# Task 2. Reproduce the lab's adult RING1B DiffBind call (260929_adult_Ring1B_3rep; ap_ml_diffbind.R:
# dba(sampleSheet) -> dba.count(summits=TRUE) -> dba.contrast(DBA_CONDITION, minMembers=2) -> dba.analyze
# -> dba.report(th=1)), then count all eight RING1B libraries on the SAME 3rep consensus peaks and refit
# DESeq2 with designs that separate the two pairs whose mutant shows Bap1 deletion (p3, p4) from the two
# whose labelled mutant does not (p1, p2).
# Run with the lab 'diffbind' conda env (DiffBind 3.16.0, DESeq2 1.46.0), read-only; outputs only in this
# unit's results/ folder. Usage: Rscript diffbind_recall.R <outdir> <ncores>
suppressPackageStartupMessages({
  library(DiffBind); library(DESeq2); library(GenomicRanges); library(BiocParallel)
})
args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]; ncores <- as.integer(args[2])
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
register(MulticoreParam(ncores))
ss <- "/data2/rs_256/workdir/DPA/samplesheets/"
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep_diffbind_results_ap.txt"
cat("start", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")

## 1. exact reproduction of the 3rep run
s3 <- read.csv(paste0(ss, "Ring1B_instance_3rep.csv"), check.names = FALSE, fileEncoding = "UTF-8-BOM")
db3 <- dba(sampleSheet = s3)
db3$config$cores <- ncores
db3 <- dba.count(db3, summits = TRUE)
db3 <- dba.contrast(db3, categories = DBA_CONDITION, minMembers = 2)
an3 <- dba.analyze(db3)
rep3 <- as.data.frame(dba.report(an3, contrast = 1, th = 1, DataType = DBA_DATA_GRANGES))
write.table(rep3, file.path(outdir, "repro_3rep_report.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("library sizes (3rep):\n"); print(dba.show(an3)[, c("ID", "Condition", "Reads")])
nl <- dba.normalize(an3, bRetrieve = TRUE)
print(nl)
labtab <- read.delim(lab)
key_lab <- paste(labtab$Peak_Chr, labtab$Peak_Start, labtab$Peak_End)
key_rep <- paste(rep3$seqnames, rep3$start, rep3$end)
m <- match(key_lab, key_rep)
cat("lab rows", nrow(labtab), "repro rows", nrow(rep3), "matched", sum(!is.na(m)), "\n")
cat("max |Fold diff|", max(abs(labtab$Fold - rep3$Fold[m]), na.rm = TRUE),
    " max |log10 FDR diff|", max(abs(log10(labtab$FDR) - log10(rep3$FDR[m])), na.rm = TRUE), "\n")
cat("calls lab up/down", sum(labtab$FDR < .05 & labtab$Fold > 0), sum(labtab$FDR < .05 & labtab$Fold < 0),
    " repro up/down", sum(rep3$FDR < .05 & rep3$Fold > 0), sum(rep3$FDR < .05 & rep3$Fold < 0), "\n")

## 2. raw counts. Attempt 1 used dba.peakset(score=DBA_SCORE_READS), which returned normalized fractional
## scores (superseded/). Here raw counts come from each counted peakset's 'Reads' column.
rawreads <- function(db) {
  # attempt 2 failed here: the per-sample peak tables do not name the coordinate columns Chr/Start/End.
  cat("peakset columns:", paste(colnames(db$peaks[[1]]), collapse = ","), "\n")
  stopifnot("Reads" %in% colnames(db$peaks[[1]]))
  m <- sapply(db$peaks, function(p) p$Reads)
  colnames(m) <- db$samples$SampleID
  kk <- function(p) paste(as.character(p[[1]]), p[[2]], p[[3]])
  k <- kk(db$peaks[[1]])
  for (p in db$peaks) stopifnot(identical(kk(p), k))
  data.frame(key = k, m, check.names = FALSE)
}
saveRDS(an3, "/data2/codex/work/scratch/opus_audit/ring1b_propagation/an3.rds")
raw3 <- rawreads(an3)
cat("3rep raw counts rows", nrow(raw3), " integer:", all(as.matrix(raw3[, -1]) == round(as.matrix(raw3[, -1]))), "\n")
cat("3rep library 'Reads' (dba.show):\n"); print(dba.show(an3)$Reads)
write.table(raw3, file.path(outdir, "counts3rep_raw_diffbind.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cons <- GRanges(rep3$seqnames, IRanges(rep3$start, rep3$end))
s4 <- read.csv(paste0(ss, "Ring1B_instance.csv"), check.names = FALSE, fileEncoding = "UTF-8-BOM")
db8 <- dba(sampleSheet = s4)
db8$config$cores <- ncores
db8 <- dba.count(db8, peaks = cons, summits = FALSE, filter = 0, minOverlap = 1)
saveRDS(db8, "/data2/codex/work/scratch/opus_audit/ring1b_propagation/db8.rds")
raw <- rawreads(db8)
libsz <- dba.show(db8)[, c("ID", "Condition", "Replicate", "Reads")]
print(libsz)
write.table(raw, file.path(outdir, "counts8_raw_on_3rep_consensus.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(libsz, file.path(outdir, "counts8_libsizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# agreement of the 8-library recount with DiffBind's own 3rep counts for the six shared libraries
mm <- match(raw3$key, raw$key)
cat("3rep keys found in 8-lib recount:", sum(!is.na(mm)), "of", nrow(raw3), "\n")
for (s in c("ctrl1", "mut1", "ctrl2", "mut2", "ctrl3", "mut3"))
  cat(s, "identical counts:", sum(raw3[[s]] == raw[[s]][mm], na.rm = TRUE), " max abs diff:", max(abs(raw3[[s]] - raw[[s]][mm]), na.rm = TRUE), "\n")

## 3. DESeq2 refits on raw counts (DiffBind default: library-size factors, full library reads)
cnt <- as.matrix(raw[, libsz$ID]); stopifnot(all(cnt == round(cnt))); storage.mode(cnt) <- "integer"
rk <- raw$key
info <- data.frame(id = libsz$ID, cond = libsz$Condition,
                   pair = c(ctrl1 = "p1", mut1 = "p1", ctrl2 = "p2", mut2 = "p2", ctrl3 = "p3", mut3 = "p3",
                            ctrl4 = "p4", mut4 = "p4")[libsz$ID], stringsAsFactors = FALSE)
info$prep <- ifelse(info$pair == "p4", "260430", "260810")
info$group <- ifelse(info$cond == "ctrl", "ctrl", ifelse(info$pair %in% c("p3", "p4"), "mutDel", "mutUndel"))
print(info)
# calibration: DESeq2 on DiffBind's own 3rep counts with DiffBind's norm factors must give 789 / 1061
c3 <- as.matrix(raw3[, c("ctrl1", "mut1", "ctrl2", "mut2", "ctrl3", "mut3")]); storage.mode(c3) <- "integer"
for (ft in c("parametric", "local")) {
  d3 <- DESeqDataSetFromMatrix(c3, data.frame(cond = factor(c("ctrl", "mut", "ctrl", "mut", "ctrl", "mut"), levels = c("ctrl", "mut"))), ~cond)
  sizeFactors(d3) <- nl$norm.factors
  d3 <- DESeq(d3, quiet = TRUE, fitType = ft)
  r3 <- results(d3)
  cat("calibration fitType", ft, ": up", sum(r3$padj < .05 & r3$log2FoldChange > 0, na.rm = TRUE),
      "down", sum(r3$padj < .05 & r3$log2FoldChange < 0, na.rm = TRUE), "\n")
}
## Superseded (attempt 3): the refits below used DESeq2 fitType "parametric"; DiffBind uses "local".
## They are kept for the record but disabled; code/refits.R holds the current refits.
if (FALSE) {
fit <- function(sel, design, contrast, label, norm = c("lib", "rle")) {
  norm <- match.arg(norm)
  ci <- info[sel, ]; for (v in c("cond", "pair", "prep", "group")) ci[[v]] <- factor(ci[[v]])
  ci$cond <- relevel(ci$cond, "ctrl"); ci$group <- relevel(ci$group, "ctrl")
  dds <- DESeqDataSetFromMatrix(cnt[, sel], ci, design)
  if (norm == "lib") {
    ls <- libsz$Reads[sel]; sizeFactors(dds) <- ls / exp(mean(log(ls)))
  } else dds <- estimateSizeFactors(dds)
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, contrast = contrast)
  data.frame(key = rk, design = label, norm = norm, log2FC = r$log2FoldChange, pvalue = r$pvalue, padj = r$padj)
}
res <- list(
  fit(info$pair %in% c("p1", "p2", "p3"), ~cond, c("cond", "mut", "ctrl"), "3rep_labelled"),
  fit(info$pair %in% c("p1", "p2", "p3"), ~cond, c("cond", "mut", "ctrl"), "3rep_labelled", "rle"),
  fit(rep(TRUE, 8), ~prep + cond, c("cond", "mut", "ctrl"), "all8_labelled_prep"),
  fit(info$pair %in% c("p3", "p4"), ~pair + cond, c("cond", "mut", "ctrl"), "deleted_p3p4_paired"),
  fit(info$pair %in% c("p3", "p4"), ~pair + cond, c("cond", "mut", "ctrl"), "deleted_p3p4_paired", "rle"),
  fit(info$pair %in% c("p1", "p2"), ~pair + cond, c("cond", "mut", "ctrl"), "undeleted_p1p2_paired"),
  fit(info$pair %in% c("p1", "p2"), ~pair + cond, c("cond", "mut", "ctrl"), "undeleted_p1p2_paired", "rle"),
  fit(rep(TRUE, 8), ~prep + group, c("group", "mutDel", "ctrl"), "all8_group_del_vs_ctrl"),
  fit(rep(TRUE, 8), ~prep + group, c("group", "mutUndel", "ctrl"), "all8_group_undel_vs_ctrl"),
  fit(rep(TRUE, 8), ~prep + group, c("group", "mutDel", "mutUndel"), "all8_group_del_vs_undel")
)
R <- do.call(rbind, res)
write.table(R, file.path(outdir, "deseq2_refits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (lab_ in unique(paste(R$design, R$norm))) {
  x <- R[paste(R$design, R$norm) == lab_, ]
  cat(sprintf("%-32s up %5d down %5d (padj<.05)\n", lab_, sum(x$padj < .05 & x$log2FC > 0, na.rm = TRUE),
              sum(x$padj < .05 & x$log2FC < 0, na.rm = TRUE)))
}
}
writeLines(capture.output(sessionInfo()), file.path(outdir, "diffbind_recall_sessionInfo.txt"))
cat("end", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
