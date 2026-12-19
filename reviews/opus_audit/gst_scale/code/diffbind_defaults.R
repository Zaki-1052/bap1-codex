# research/reviews/opus_audit/gst_scale/code/diffbind_defaults.R
# Reads DiffBind 3.16 defaults and internal code from the lab 'diffbind' env (read-only) to establish how the
# adult GST calls were normalized: dba.normalize/dba.count/dba.analyze formals, pv.normalize default resolution,
# library size computation (pv.getCountsLowMem), DESeq2 size factors (pv.DEinitDESeq2), fold shrinkage
# (pv.DESeq2ContrastResults), and the stored Reads/lib.sizes in the lab's P13 and P12 DiffBind objects.
suppressPackageStartupMessages(library(DiffBind))
cat("DiffBind", as.character(packageVersion("DiffBind")), "\n")
print(formals(dba.normalize)[c("normalize", "library", "background", "method")])
cat("DBA_NORM_DEFAULT=", DBA_NORM_DEFAULT, " DBA_LIBSIZE_DEFAULT=", DBA_LIBSIZE_DEFAULT, "\n")
print(formals(dba.count)[c("summits", "bRemoveDuplicates", "minOverlap", "score", "mapQCth", "bUseSummarizeOverlaps")])
print(formals(dba.analyze)[c("method", "bBlacklist", "bGreylist")])
pn <- deparse(DiffBind:::pv.normalize); cat("--- pv.normalize lines 1-3, 145-170\n"); cat(pn[c(1:3, 145:170)], sep = "\n")
cat("--- pv.getCountsLowMem\n"); cat(deparse(DiffBind:::pv.getCountsLowMem), sep = "\n")
cat("--- pv.DEinitDESeq2 (size factors)\n"); d <- deparse(DiffBind:::pv.DEinitDESeq2); cat(d[grep("sizeFactors|libsize", d)], sep = "\n")
cat("--- pv.DESeq2ContrastResults head\n"); cat(deparse(DiffBind:::pv.DESeq2ContrastResults)[1:32], sep = "\n")
for (f in c("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P13/diffbind_meCP2_object.rds",
            "/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P12_260528/diffbind_object.rds")) {
  o <- readRDS(f); cat("---", f, "\n")
  print(rbind(ID = o$class["ID", ], Reads = o$class["Reads", ]))
  if (!is.null(o$norm$DESeq2)) cat("lib.method", o$norm$DESeq2$lib.method, "norm.method", o$norm$DESeq2$norm.method, "\n")
  cat("summits", o$summits, " config doBlacklist:", format(o$config$doBlacklist), "\n")
}
