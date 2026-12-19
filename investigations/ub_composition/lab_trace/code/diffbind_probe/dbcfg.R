# research/investigations/ub_composition/lab_trace/code/diffbind_probe/dbcfg.R
# Run with /home/ubuntu/miniconda3/envs/diffbind/bin/Rscript (DiffBind 3.16.0); read-only probe of defaults.
suppressMessages(library(DiffBind))
data(tamoxifen_peaks)
cat("AnalysisMethod:", tamoxifen$config$AnalysisMethod, " DBA_DESEQ2=", DBA_DESEQ2, " DBA_EDGER=", DBA_EDGER, "\n")
cat("doBlacklist:", tamoxifen$config$doBlacklist, " doGreylist:", tamoxifen$config$doGreylist, "\n")
cat("bUsePval:", tamoxifen$config$bUsePval, " th:", tamoxifen$config$th, "\n")
