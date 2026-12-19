# research/reviews/opus_audit/norm_literature/verify/code/diffbind_default.R
# Print how DiffBind (installed lab env) resolves normalize=DBA_NORM_DEFAULT
# when dba.analyze is called without a prior dba.normalize.
suppressPackageStartupMessages(library(DiffBind))
cat("DiffBind", as.character(packageVersion("DiffBind")), "\n")
print(formals(dba.normalize)[c("method","normalize","library","background","spikein","offsets")])
src <- deparse(DiffBind:::pv.normalize)
hits <- grep("DBA_NORM_DEFAULT|NORM_LIB|LIBSIZE_FULL|default", src)
for (h in hits) cat(sprintf("%4d: %s\n", h, src[h]))
cat("DBA_NORM_DEFAULT =", DBA_NORM_DEFAULT, "; DBA_NORM_LIB =", DBA_NORM_LIB, "; DBA_LIBSIZE_DEFAULT =", DBA_LIBSIZE_DEFAULT, "; DBA_LIBSIZE_FULL =", DBA_LIBSIZE_FULL, "\n")
# context around the default resolution
cat("---- pv.normalize lines 130-200 ----\n")
cat(sprintf("%4d: %s\n", 130:200, src[130:200]), sep="")
cat("---- default AnalysisMethod in dba() config ----\n")
print(formals(dba)$config)
cat("DBA_DESEQ2 =", DBA_DESEQ2, "; DBA_EDGER =", DBA_EDGER, "\n")
