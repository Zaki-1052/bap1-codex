# research/investigations/ub_composition/lab_trace/code/diffbind_probe/dbsummits.R
# Run with /home/ubuntu/miniconda3/envs/diffbind/bin/Rscript (DiffBind 3.16.0); read-only probe of defaults.
suppressMessages(library(DiffBind))
f <- deparse(dba.count)
cat(grep("summits", f, value=TRUE), sep="\n")
f2 <- deparse(DiffBind:::pv.counts)
cat("---pv.counts\n"); cat(head(grep("summits", f2, value=TRUE), 30), sep="\n")
cat("DBA config doBlacklist/doGreylist/AnalysisMethod:\n"); print(DiffBind:::DBA$config[c("doBlacklist","doGreylist","AnalysisMethod")])
