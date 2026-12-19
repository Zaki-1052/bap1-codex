# research/investigations/ub_composition/lab_trace/code/diffbind_probe/dbdefaults.R
# Run with /home/ubuntu/miniconda3/envs/diffbind/bin/Rscript (DiffBind 3.16.0); read-only probe of defaults.
suppressMessages(library(DiffBind))
cat("DiffBind", as.character(packageVersion("DiffBind")), "\n")
print(formals(dba.normalize))
cat("DBA_NORM_DEFAULT=", DBA_NORM_DEFAULT, " DBA_NORM_LIB=", DBA_NORM_LIB, " DBA_LIBSIZE_DEFAULT=", DBA_LIBSIZE_DEFAULT, " DBA_LIBSIZE_FULL=", DBA_LIBSIZE_FULL, "\n")
print(formals(dba.analyze)[c("method","bBlacklist","bGreylist","bReduceObjects")])
print(formals(dba.count)[c("summits","filter","bRemoveDuplicates","minCount","score","bScaleControl","bSubControl")])
f <- deparse(DiffBind:::pv.normalize)
cat(head(grep("LIBSIZE|default|DEFAULT|NORM_LIB|RLE|TMM", f, value=TRUE), 60), sep="\n")
