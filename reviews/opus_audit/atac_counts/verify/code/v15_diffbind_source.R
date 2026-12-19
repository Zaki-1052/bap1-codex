# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v15_diffbind_source.R
# Dump the installed DiffBind 3.16 code relevant to library normalization and fold-change shrinkage (read-only).
suppressMessages(library(DiffBind))
ns <- ls(asNamespace("DiffBind"), all.names = TRUE)
for (f in ns) { fn <- get(f, envir = asNamespace("DiffBind"))
  if (is.function(fn)) { s <- deparse(fn); h <- grep("lfcShrink|fitType|bSubControl|DBA_LIBSIZE|libsize.*PV_READS", s, value = TRUE)
    if (length(h)) { cat("==", f, "\n"); cat(head(h, 6), sep = "\n") } } }
print(DiffBind:::pv.DESeq2)
print(DiffBind:::pv.DESeq2ContrastResults)
print(DiffBind:::pv.normfacsLIB)
cat("DiffBind version:", as.character(packageVersion("DiffBind")), "\n")
