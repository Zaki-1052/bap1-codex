# research/reviews/opus_audit/diffbind_runs/verify/code/v_diffbind_src.R
# Print DiffBind's own source for dba.count defaults and dba.plotPCA contrast handling.
suppressMessages(library(DiffBind))
cat("DiffBind", as.character(packageVersion("DiffBind")), "\n")
cat("dba.count formals summits =", deparse(formals(dba.count)$summits), "\n")
cat("dba.plotPCA formals:\n"); print(names(formals(dba.plotPCA)))
src <- deparse(body(dba.plotPCA)); i <- grep("contrast|getPlotData|th|bUsePval", src); cat(src[unique(sort(c(i)))], sep="\n")
cat("\n--- DiffBind:::pv.getPlotData lines mentioning contrast / threshold ---\n")
s2 <- deparse(DiffBind:::pv.getPlotData); j <- grep("contrast|th\\b|thresh|DB|bDB|sites", s2); cat(s2[j][1:min(60,length(j))], sep="\n")
