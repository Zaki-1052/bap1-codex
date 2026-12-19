# investigations/polycomb/code/dba_selected.R
# Inspect the locally available threshold and log transformations in DiffBind, preserving version.
options(warn=1)
suppressPackageStartupMessages(library(DiffBind))
ns <- asNamespace("DiffBind")
cat("DiffBind",as.character(packageVersion("DiffBind")),find.package("DiffBind"),"\n")
queries <- c("pv.getPlotData","pv.pcmask","pv.plotPCA","dba.plotHeatmap",
             "pv.DBAreport","dba.plotMA","pv.plotMA","dba.normalize","dba.count")
for (name in queries) {
  if (!exists(name, ns, inherits=FALSE)) {cat("not found",name,"\n"); next}
  f <- get(name,ns)
  text <- deparse(body(f),width.cutoff=155)
  hits <- grep("log2|log10|\\bth\\b|bUsePval|bLog|bPCA|normalize|Log2|Fold|prcomp|pv\\.pc|DBA_NORM|DBA_LIB|score|dba\\.report|pv\\.DBAreport|bCounts|contrasts|pv\\.getPlotData|[cC]oncentr|[bB]inding|princomp|bNormalized|design|bBlacklist|mapQC|bUseSummarize",text)
  range <- sort(unique(c(hits,hits-1,hits+1)))
  range <- range[range>0&range<=length(text)]
  if (name %in% c("pv.getPlotData","pv.pcmask")) range <- seq_along(text)
  cat("\nFunction",name,"\n")
  print(formals(f))
  for(i in range) cat(i,text[i],"\n")
}
cat("Possible expression and normalization helpers\n")
for(key in ls(ns)) {
  f <- get(key,ns)
  if(!is.function(f)) next
  text <- deparse(body(f),width.cutoff=160)
  hit <- grep("log2\\(.*[Cc]onc|[Cc]onc.*<-[ ]*log2|[cC]oncentration.*log|log2\\(.*[mM]ean|log2\\(.*[Cc]ounts|DBA_LIBSIZE_FULL.*rep|norm.*DBA_LIBSIZE_FULL",text)
  if(length(hit)) for (i in hit) cat(key,i,text[i],"\n")
}
print(sessionInfo())
