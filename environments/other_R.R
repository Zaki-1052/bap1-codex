# environments/other_R.R
# Separate installations used by different stages of the investigation.
v <- commandArgs(trailingOnly=TRUE)
stopifnot(length(v)==2L)
p <- as.data.frame(installed.packages(noCache=TRUE)[,c("Package","Version","LibPath","Built")])
write.table(p,file.path(v[1],paste0(v[2],"_R.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
cat(v[2],R.version.string,"\n")
print(.libPaths())
for(n in switch(v[2],cleave=c("DESeq2","tximport"),R_env=c("regioneR","regioneReloaded"),diffHiC="edgeR",R_pg="GenomicRanges")) {
  cat(n,as.character(packageVersion(n)),find.package(n),"\n")
}
