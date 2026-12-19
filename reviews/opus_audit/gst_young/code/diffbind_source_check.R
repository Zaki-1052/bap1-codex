# research/reviews/opus_audit/gst_young/code/diffbind_source_check.R
# Prints the DESeq2 calls inside DiffBind 3.16.0 (lab R_env) that define the "DiffBind-equivalent" settings.
ns <- asNamespace("DiffBind")
for (k in c("pv.DESeq2","pv.DESeq2ContrastResults","pv.allDESeq2")) {
  txt <- deparse(get(k, envir=ns))
  idx <- grep("results[(]|lfcShrink|independentFiltering|nbinomWaldTest|DESeq[(]|sizeFactors|fitType|estimateDispersions", txt)
  cat("=====", k, "\n")
  print(txt[sort(unique(unlist(lapply(idx, function(i) max(1,i-1):min(length(txt), i+2)))))])
}
