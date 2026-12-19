# research/reviews/opus_audit/diffbind_runs/code/mate_counting_test.R
# Sensitivity test: does counting each mate as a read (the summits=TRUE pass;
# library sizes exactly twice those of the paired-end summits=200 recount)
# inflate the number of FDR<0.05 calls? Take the raw counts of the replayed
# P12 H2AK119ub full-peak run, refit DESeq2 with DiffBind's library-size factors
# (normalize = lib, full library), then refit on round(counts/2).
suppressMessages({library(DiffBind); library(DESeq2); library(BiocParallel)})
register(SerialParam())
args <- commandArgs(trailingOnly = TRUE)
dbF <- readRDS(args[1])
dbF$config$RunParallel <- FALSE
dbF <- dba.contrast(dbF, categories = DBA_CONDITION, minMembers = 2)
dbFa <- dba.analyze(dbF, bParallel = FALSE)
rep <- dba.report(dbFa, th = 1)
cat("DiffBind calls:", sum(rep$FDR < 0.05), "\n")
# raw read counts per consensus region are stored in the Reads column of each
# sample's peak table (dba.peakset(bRetrieve=TRUE) returned normalized values)
cnt <- sapply(dbFa$peaks, function(p) p$Reads)
colnames(cnt) <- dbFa$class["ID", ]
cat("count columns:", colnames(cnt), "\n"); print(head(cnt, 3)); print(dbFa$class[c("ID","Condition"), ])
cond <- factor(dbFa$class["Condition", colnames(cnt)], levels = c("ctrl", "mut"))
print(table(cond))
norm <- dba.normalize(dbFa, bRetrieve = TRUE)
fit <- function(m, sf, label) {
  dds <- DESeqDataSetFromMatrix(round(m), data.frame(cond = cond), ~cond)
  sizeFactors(dds) <- sf
  dds <- DESeq(dds, quiet = TRUE)
  for (ind in c(TRUE, FALSE)) {
    r <- results(dds, contrast = c("cond", "mut", "ctrl"), independentFiltering = ind)
    cat(sprintf("%s (independentFiltering=%s): FDR<0.05 = %d (up %d, down %d)\n", label, ind,
                sum(r$padj < 0.05, na.rm = TRUE), sum(r$padj < 0.05 & r$log2FoldChange > 0, na.rm = TRUE),
                sum(r$padj < 0.05 & r$log2FoldChange < 0, na.rm = TRUE)))
  }
}
cat("library sizes:", norm$lib.sizes, "\nnorm factors:", round(norm$norm.factors, 4), "\n")
fit(cnt, norm$norm.factors, "mate counts as in run")
fit(cnt / 2, norm$norm.factors, "counts halved (fragment-like)")
