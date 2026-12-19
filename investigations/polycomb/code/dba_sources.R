# investigations/polycomb/code/dba_sources.R
# Check the local behavior of the archived candidate analysis functions without rerunning on lab BAMs.
options(warn=1)
suppressPackageStartupMessages(library(DiffBind))
cat("Package directory",find.package("DiffBind"),"\n")
print(sessionInfo())
ns <- asNamespace("DiffBind")
objects <- ls(ns,all.names=TRUE)
cat("Related objects\n")
print(grep("PCA|pca|config|Config|Count|consensus|DESeq|deseq|dba.norm|Normalize",objects,value=TRUE))
for (x in c("dba.plotPCA","dba.report","dba.analyze","dba.contrast","dba.count","dba.normalize")) {
  cat("\n",x," signatures\n")
  print(formals(get(x,ns)))
}
print(get("dba.plotPCA",ns))
cat("Definitions used by PCA and contrast setup\n")
keys <- grep("^pv.*[Pp][Cc][Aa]|[Cc]onfig|^dba$|^dba\\.report$|^dba\\.count$|^dba\\.analyze$|^dba\\.contrast$|^dba\\.normalize$",objects,value=TRUE)
for(x in keys){
  fn<-get(x,ns)
  if(!is.function(fn)) next
  body_text<-deparse(body(fn),width.cutoff=135)
  hit<-grep("config.*th|0\\.05|report|dba\\.count|DBA_DESEQ|DBA_NORM|DBA_LIBSIZE|contrast|thresh|bUsePval|princomp|prcomp|scale\\(",body_text)
  if(length(hit)==0) next
  cat("\n",x,"relevant statements\n")
  for(i in hit) cat(i,body_text[i],"\n")
}
cat("Objects with a numeric or documented configuration threshold\n")
for(x in objects[!grepl("^\\.",objects)]){
  fn<-get(x,ns)
  if (!is.function(fn)) next
  body_text<-deparse(body(fn),width.cutoff=145)
  hit<-grep("th\\s*(<-|=)\\s*0\\.05|th\\s*(<-|=)\\s*DBA|config\\$th\\s*(<-|=)|pca\\s*<-\\s*prcomp|PC\\s*<-\\s*prcomp|scaled\\s*=|prcomp\\(",body_text)
  if (length(hit)) for(i in hit) cat(x,i,body_text[i],"\n")
}
cat("Report type constants\n")
for (name in c("DBA_DESEQ2","DBA_EDGER","DBA_NORM_DEFAULT","DBA_LIBSIZE_FULL","DBA_SCORE_NORMALIZED")) {
  if(name %in% objects) cat(name,as.character(get(name,ns)),"\n")
}
