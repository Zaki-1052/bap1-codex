# investigations/polycomb/code/extract_k36.R
# Access precomputed peak count data without changing the original DiffBind object.
f <- file.path(Sys.getenv("REPOS"), "mariner_hi-c/peaks/H3K36me3/all/diffbind_H3K36me32_all_object.rds")
d <- readRDS(f)
x <- d$binding
stopifnot(inherits(d,"DBA"), nrow(x)==39675L, ncol(x)==15L, length(d$peaks)==12L)
labs <- as.character(d$samples$SampleID)
stopifnot(identical(labs,unname(colnames(x)[4:15])))
factors <- numeric(length(labs))
for (i in seq_along(labs)) {
  p <- d$peaks[[i]]
  stopifnot(all(p$start==x[,"START"]), all(p$end==x[,"END"]),
            all(as.character(p$seqnames)==d$chrmap[x[,"CHR"]]),max(abs(p$Score-x[,i+3]))<1e-10,
            all(is.finite(p$Score)), all(p$Reads>=0), all(p$Reads==round(p$Reads)))
  factors[i] <- median(p$Score[p$Reads>0]/p$Reads[p$Reads>0])
  stopifnot(max(abs(p$Score-p$Reads*factors[i]))<1e-7)
}
print(d$samples[,c("SampleID","Factor","Condition","Replicate")])
print(d$norm$DESeq2[c("lib.method","lib.sizes","norm.method","norm.facs")])
print(factors)
print(sessionInfo())
op <- data.frame(chrom=d$chrmap[x[,"CHR"]],start=x[,"START"]-1,end=x[,"END"],x[,4:15],check.names=FALSE)
stopifnot(all(op$end-op$start>0))
fh <- gzfile(file.path(Sys.getenv("PCWORK"),"k36me3_dba.tsv.gz"),"wt")
write.table(op,fh,sep="\t",quote=FALSE,row.names=FALSE)
close(fh)
write.table(data.frame(sample=labs,factor=factors),file.path(Sys.getenv("PC"),"results","k36me3_normalization.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
