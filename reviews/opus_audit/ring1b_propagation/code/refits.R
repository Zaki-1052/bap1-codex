# research/reviews/opus_audit/ring1b_propagation/code/refits.R
# DESeq2 refits of the adult RING1B consensus peaks (lab 3rep run, 17,175 peaks) on all eight libraries.
# Calibration facts (logs/diffbind_recall.log, logs/inspect_counts.log):
#  * DiffBind's own 3rep DESeq2 used per-peak 'Reads' that count both mates (about 2x fragments), library-size
#    factors (full library) and fitType "local"; DESeq2 with those inputs reproduces 789 up / 1,061 down exactly.
#  * The eight-library recount (dba.count(peaks=consensus, summits=FALSE)) counts fragments (pairs), about half.
# So every design is fitted twice: on fragment counts ("frag") and on 2 x fragment counts ("x2", read-equivalent,
# for comparability with the lab's call numbers). Size factors: full-library sizes (DiffBind default) or DESeq2
# median-of-ratios over peaks ("rle"). fitType "local" throughout (DiffBind's setting).
# Usage: Rscript refits.R <outdir>
suppressPackageStartupMessages({library(DiffBind); library(DESeq2)})
outdir <- commandArgs(trailingOnly = TRUE)[1]
sc <- "/data2/codex/work/scratch/opus_audit/ring1b_propagation/"
db8 <- readRDS(paste0(sc, "db8.rds"))
p <- db8$peaks
k <- paste(p[[1]][[1]], p[[1]][[2]], p[[1]][[3]])
for (q in p) stopifnot(identical(paste(q[[1]], q[[2]], q[[3]]), k))
cnt <- sapply(p, function(q) q$Reads); colnames(cnt) <- db8$samples$SampleID
stopifnot(all(cnt == round(cnt))); storage.mode(cnt) <- "integer"
libsz <- dba.show(db8)[, c("ID", "Reads")]
stopifnot(identical(libsz$ID, colnames(cnt)))
write.table(data.frame(key = k, cnt, check.names = FALSE), file.path(outdir, "counts8_raw_on_3rep_consensus.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(libsz, file.path(outdir, "counts8_libsizes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
info <- data.frame(id = libsz$ID, cond = ifelse(grepl("mut", libsz$ID), "mut", "ctrl"),
                   pair = paste0("p", sub("\\D+", "", libsz$ID)), stringsAsFactors = FALSE)
info$prep <- ifelse(info$pair == "p4", "260430", "260810")
info$group <- ifelse(info$cond == "ctrl", "ctrl", ifelse(info$pair %in% c("p3", "p4"), "mutDel", "mutUndel"))
print(info)
fit <- function(sel, design, contrast, label, norm, scale) {
  ci <- info[sel, ]; for (v in c("cond", "pair", "prep", "group")) ci[[v]] <- factor(ci[[v]])
  ci$cond <- relevel(ci$cond, "ctrl"); ci$group <- relevel(ci$group, "ctrl")
  dds <- DESeqDataSetFromMatrix(cnt[, sel] * as.integer(scale), ci, design)
  if (norm == "lib") {
    ls <- libsz$Reads[sel]; sizeFactors(dds) <- ls / mean(ls)
  } else dds <- estimateSizeFactors(dds)
  dds <- DESeq(dds, quiet = TRUE, fitType = "local")
  r <- results(dds, contrast = contrast)
  data.frame(key = k, design = label, norm = norm, counts = ifelse(scale == 1, "frag", "x2"),
             log2FC = r$log2FoldChange, pvalue = r$pvalue, padj = r$padj)
}
specs <- list(
  list(info$pair %in% c("p1", "p2", "p3"), ~cond, c("cond", "mut", "ctrl"), "3rep_labelled"),
  list(rep(TRUE, 8), ~prep + cond, c("cond", "mut", "ctrl"), "all8_labelled_prep"),
  list(info$pair %in% c("p3", "p4"), ~pair + cond, c("cond", "mut", "ctrl"), "deleted_p3p4_paired"),
  list(info$pair %in% c("p1", "p2"), ~pair + cond, c("cond", "mut", "ctrl"), "undeleted_p1p2_paired"),
  list(info$pair %in% c("p1", "p3"), ~pair + cond, c("cond", "mut", "ctrl"), "p1p3_paired_mixed"),
  list(info$pair %in% c("p2", "p3"), ~pair + cond, c("cond", "mut", "ctrl"), "p2p3_paired_mixed"),
  list(rep(TRUE, 8), ~prep + group, c("group", "mutDel", "ctrl"), "all8_group_del_vs_ctrl"),
  list(rep(TRUE, 8), ~prep + group, c("group", "mutUndel", "ctrl"), "all8_group_undel_vs_ctrl"),
  list(rep(TRUE, 8), ~prep + group, c("group", "mutDel", "mutUndel"), "all8_group_del_vs_undel"))
res <- list()
for (s in specs) for (norm in c("lib", "rle")) for (scale in c(1, 2)) {
  res[[length(res) + 1]] <- do.call(fit, c(s, list(norm = norm, scale = scale)))
}
R <- do.call(rbind, res)
write.table(R, gzfile(file.path(outdir, "deseq2_refits.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
S <- aggregate(cbind(up = padj < .05 & log2FC > 0, down = padj < .05 & log2FC < 0) ~ design + norm + counts,
               data = transform(R, padj = ifelse(is.na(padj), 1, padj)), FUN = sum)
print(S[order(S$design, S$norm, S$counts), ], row.names = FALSE)
write.table(S, file.path(outdir, "deseq2_refit_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(outdir, "refits_sessionInfo.txt"))
