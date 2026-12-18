# investigations/acquisition/normalization.R
# TMM factors use total library size but omit the genomic artifact regions from their estimation.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1, packageVersion("edgeR")=="4.4.0")
dir <- args[1]
x <- read.delim(file.path(dir, "meta.tsv"), check.names=FALSE)
f <- file.path(dir,"counts.bin")
n <- unique(x$bins)
stopifnot(length(n)==1L, file.size(f)==4*n*nrow(x))
y <- matrix(readBin(f,integer(),n=n*nrow(x),size=4L,endian="little"),nrow=n)
stopifnot(all(y>=0),all(colSums(y)==x$total_retained))
colnames(y) <- x$sample
for (method in c("TMM","TMMwsp")){
    f <- calcNormFactors(y,lib.size=x$unique,method=method)
    stopifnot(identical(names(f),colnames(y)),all(is.finite(f)),abs(mean(log(f)))<1e-6)
    x[[method]] <- f
}
print(x)
print(sessionInfo())
write.table(x,file.path(dir,"results.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
