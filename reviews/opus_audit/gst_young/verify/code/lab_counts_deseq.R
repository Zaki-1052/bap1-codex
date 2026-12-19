# research/reviews/opus_audit/gst_young/verify/code/lab_counts_deseq.R
# Refit the lab's adult 7 v 7 on the lab's OWN DiffBind counts (recovered from its saved normalized counts
# by lab_counts.py), with and without a sequencing-run term. Independent of the auditor's fragment store.
# DESeq2 as DiffBind 3.16 calls it: size factors = library size / mean (recovered f), fitType = "local",
# nbinomWaldTest, results() defaults, NA padj -> 1. Rows with all-zero counts dropped (DiffBind filter.val = 1).
suppressMessages({library(DESeq2); library(data.table)})
SCR <- "/data2/codex/work/scratch/opus_audit/gst_young_verify"
RES <- "/data2/codex/research/reviews/opus_audit/gst_young/verify/results"
M <- fread(file.path(SCR, "lab_adult_raw_counts.tsv.gz"))
f <- fread(file.path(RES, "lab_adult_sizefactors.tsv"))
libs <- f$lib
X <- as.matrix(M[, ..libs]); rownames(X) <- M$GeneID
cd <- data.frame(row.names = libs,
                 cond = factor(ifelse(grepl("mut", libs), "mut", "ctrl"), levels = c("ctrl", "mut")),
                 run = factor(ifelse(libs %in% c("S47ctrl1", "S48mut1", "S49ctrl2", "S50mut2"), "r250724", "r250917")))
print(cd)
lab <- fread("/data2/rs_256/workdir/DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt")
lab[, GeneID := paste0(seqnames, ":", start, "-", end)]
aut <- paste0("chr", 1:19)
fit <- function(design, fitType = "local") {
  keep <- rowSums(X) > 0
  dds <- DESeqDataSetFromMatrix(X[keep, ], cd, design)
  sizeFactors(dds) <- f$f / mean(f$f)
  dds <- suppressMessages(estimateDispersions(dds, fitType = fitType, quiet = TRUE))
  dds <- nbinomWaldTest(dds, quiet = TRUE)
  r <- results(dds, name = "cond_mut_vs_ctrl")
  p <- r$padj; p[is.na(p)] <- 1
  data.table(GeneID = rownames(r), lfc = r$log2FoldChange, pvalue = r$pvalue, padj = p)
}
summ <- function(r, tag) {
  r <- merge(r, lab[, .(GeneID, seqnames, Fold, FDR)], by = "GeneID")
  s <- r$padj < 0.05; a <- r$seqnames %in% aut; ls <- r$FDR < 0.05
  data.table(model = tag, calls = sum(s), up = sum(s & r$lfc > 0), down = sum(s & r$lfc < 0),
             calls_aut = sum(s & a), up_aut = sum(s & a & r$lfc > 0), down_aut = sum(s & a & r$lfc < 0),
             lab_calls = sum(ls), shared_with_lab = sum(s & ls), lab_retained_frac = sum(s & ls) / sum(ls),
             sign_agree_shared = mean(sign(r$lfc[s & ls]) == sign(r$Fold[s & ls])),
             cor_padj_log10_vs_lab = cor(log10(r$padj + 1e-300), log10(r$FDR + 1e-300)))
}
out <- rbindlist(list(
  summ(fit(~cond), "lab counts, ~cond (lab design)"),
  summ(fit(~run + cond), "lab counts, ~run + cond"),
  summ(fit(~cond, "parametric"), "lab counts, ~cond, fitType parametric"),
  summ(fit(~run + cond, "parametric"), "lab counts, ~run + cond, fitType parametric")
))
print(out)
fwrite(out, file.path(RES, "lab_counts_run_term.tsv"), sep = "\t")
sessionInfo()
