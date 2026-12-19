# research/reviews/opus_audit/gst_runs/code/aug_s48_sensitivity.R
# The 250724_index_42 (S48mut1) BAM on disk lacks the proper-pair filter
# (samtools view -f 3 -F 4 -F 8) that every other GST BAM carries (see
# logs/s48_bam_check.log). Sensitivity: refit the Aug genotype contrast from
# its exported counts (raw = normalized / one-count step, the smallest gap
# between distinct values per column; attempt 1 used the smallest positive
# value, which is 2 counts in three columns, and failed its integrality check),
# DESeq2 as DiffBind 3.16 sets it up, (a) all 14 libraries (must reproduce
# 8,248 calls), (b) without S48mut1. Output: results/aug_s48_sensitivity.tsv
suppressPackageStartupMessages(library(DESeq2))
here <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
dpa <- "/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/"
n <- read.csv(file.path(dpa, "260806_MeCP2_adult_filtered_final_normalized_counts.csv"), check.names = FALSE)
lab <- read.delim(file.path(dpa, "260806_MeCP2_adult_filtered_final_diffbind_results.txt"))
cols <- grep("ctrl|mut", names(n), value = TRUE)
v <- as.matrix(n[, cols]); fac <- apply(v, 2, function(x) min(diff(sort(unique(c(0, x))))))
raw <- sweep(v, 2, fac, "/"); stopifnot(max(abs(raw - round(raw))) < 1e-6); raw <- round(raw); storage.mode(raw) <- "integer"
key_n <- paste(n$seqnames, n$start, n$end); key_l <- paste(lab$seqnames, lab$start, lab$end)
lab <- lab[match(key_n, key_l), ]; stopifnot(!anyNA(lab$FDR))
fit <- function(keep) {
  cd <- data.frame(row.names = keep, cond = factor(ifelse(grepl("mut", keep), "mut", "ctrl"), levels = c("ctrl", "mut")))
  dds <- DESeqDataSetFromMatrix(raw[, keep], cd, ~ cond)
  sf <- 1 / fac[keep]; sizeFactors(dds) <- sf / mean(sf)
  dds <- estimateDispersions(dds, fitType = "local", quiet = TRUE); dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, contrast = c("cond", "mut", "ctrl")); r$padj[is.na(r$padj)] <- 1; as.data.frame(r)
}
r14 <- fit(cols); r13 <- fit(setdiff(cols, "S48mut1"))
lab_call <- ifelse(lab$FDR < .05, sign(lab$Fold), 0)
summ <- function(name, r) { call <- ifelse(r$padj < .05, sign(r$log2FoldChange), 0)
  data.frame(model = name, calls = sum(call != 0), up = sum(call == 1), down = sum(call == -1),
             lab_calls_retained_same_sign = sum(call == lab_call & lab_call != 0), lab_calls = sum(lab_call != 0),
             opposite_sign_calls = sum(call * lab_call == -1)) }
out <- rbind(summ("Aug refit, 14 libraries", r14), summ("Aug refit, without S48mut1 (7 ctrl v 6 mut)", r13))
out$lab_up <- sum(lab_call == 1); out$lab_down <- sum(lab_call == -1)
print(out, row.names = FALSE)
write.table(out, file.path(here, "results", "aug_s48_sensitivity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
