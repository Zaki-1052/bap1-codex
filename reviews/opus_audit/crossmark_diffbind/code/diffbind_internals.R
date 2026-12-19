# research/reviews/opus_audit/crossmark_diffbind/code/diffbind_internals.R
# Print the DiffBind 3.16 internals that decide how a DESeq2 analysis is fitted and reported,
# so the recount can emulate it. Read-only.
suppressMessages(library(DiffBind))
ns <- asNamespace("DiffBind")
pat <- "fitType|nbinomWaldTest|DESeq\\(|results\\(|lfcShrink|independentFiltering|cooksCutoff|p\\.adjust|sizeFactors|normFactors|Fold|Conc"
for (fn in c("pv.DESeq2design", "pv.DESeq2ContrastResults", "pv.allDESeq2", "pv.DEinitDESeq2")) {
  d <- deparse(get(fn, ns))
  h <- grep(pat, d, value = TRUE)
  cat("==", fn, "\n"); cat(paste0("   ", h), sep = "\n")
}

# Context around the dispersion fit and the shrinkage call
d <- deparse(get("pv.DESeq2design", ns))
i <- grep("fittype <-|fitType = fittype|estimateDispersions", d)
for (j in i) cat(d[max(1, j - 3):min(length(d), j + 3)], "-----", sep = "\n")
d2 <- deparse(get("pv.DESeq2ContrastResults", ns))
i <- grep("lfcShrink", d2)
cat(d2[max(1, min(i) - 8):min(length(d2), max(i) + 6)], sep = "\n")
