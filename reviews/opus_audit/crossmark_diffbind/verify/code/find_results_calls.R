# research/reviews/opus_audit/crossmark_diffbind/verify/code/find_results_calls.R
# List DiffBind namespace functions that call DESeq2 results()/lfcShrink or set independentFiltering.
suppressMessages(library(DiffBind)); ns <- asNamespace("DiffBind")
for (fn in ls(ns)) { f <- get(fn, ns); if (is.function(f)) { s <- deparse(f); i <- grep("independentFiltering|DESeq2::results|results[(]", s)
  if (length(i)) { cat("##", fn, "\n"); cat(s[i], sep="\n"); cat("\n") } } }
