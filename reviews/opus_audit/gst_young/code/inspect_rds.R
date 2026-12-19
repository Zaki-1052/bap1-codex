# research/reviews/opus_audit/gst_young/code/inspect_rds.R
# Read-only inspection of the lab's saved DiffBind objects for the P12 (2 v 2) and P13 (5 v 5) GST runs:
# configuration, normalization, contrast design and number of sites at FDR < 0.05 / 0.1.
suppressMessages(library(DiffBind))
cat("DiffBind", as.character(packageVersion("DiffBind")), "\n")
f <- c(P12="/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P12_260528/diffbind_object.rds",
       P13="/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P13/diffbind_meCP2_object.rds")
for (k in names(f)) {
  cat("=====", k, f[k], "\n")
  o <- readRDS(f[k])
  print(o)
  cat("summits:", o$summits, " minOverlap:", o$minOverlap, "\n")
  cat("config fields:\n"); str(o$config[c("AnalysisMethod","bUsePval","th","design","DataType","minQCth","mapQCth","bRemoveDuplicates","doBlacklist","doGreylist","bUseSummarizeOverlaps","singleEnd","fragmentSize","scanbamparam","bCorPlot")], max.level=1)
  cat("norm:\n"); str(o$norm, max.level=3)
  cat("design:", o$design, "\n")
  if (!is.null(o$contrasts)) {
    for (i in seq_along(o$contrasts)) { cat("contrast", i, ":", o$contrasts[[i]]$name1, "vs", o$contrasts[[i]]$name2, "\n") }
    r <- tryCatch(dba.report(o, th=1), error=function(e) {cat("report err", conditionMessage(e), "\n"); NULL})
    if (!is.null(r)) { cat("n sites", length(r), " FDR<0.05:", sum(r$FDR<0.05), " FDR<0.1:", sum(r$FDR<0.1), " min FDR:", min(r$FDR), "\n") }
  }
  cat("libsizes:\n"); print(dba.show(o, attributes=c(DBA_ID, DBA_CONDITION))); print(o$class["Reads",])
}
