# investigations/development/code/lift_frank.R
# Preserve reciprocal mm9 to mm10 correspondence at external summits.
suppressPackageStartupMessages({library(rtracklayer);library(data.table)})
setDTthreads(2L)
out <- file.path(Sys.getenv("RESEARCH"),"investigations/development/results")
ref <- file.path(Sys.getenv("WORK"),"reference_data")
forward <- import.chain(file.path(ref,"mm9ToMm10.over.chain"))
backward <- import.chain(file.path(ref,"mm10ToMm9.over.chain"))
x <- as.data.table(read.delim(gzfile(file.path(out,"frank_mm9.tsv.gz")),stringsAsFactors=FALSE))
one <- function(w,chain) {
    lift <- liftOver(w,chain)
    keep <- which(lengths(lift)==1)
    z <- unlist(lift[keep],use.names=FALSE)
    stopifnot(all(width(z)==1L))
    names(z) <- names(w)[keep]
    z
}
g <- GRanges(x$chrom,IRanges(x$center+1L,width=1L),strand="+")
names(g) <- as.character(seq_along(g))
h <- one(g,forward)
bk <- one(h,backward)
orig <- g[names(bk)]
sel <- which(as.character(seqnames(bk)) == as.character(seqnames(orig)) & start(bk) == start(orig) & as.character(strand(bk)) == as.character(strand(orig)))
ok <- h[names(bk)[sel]]
shifted <- lapply(c(-200,200,-1000,1000),function(s) {
    v <- one(IRanges::shift(g,s),forward)
    k <- match(names(ok),names(v))
    res <- rep(FALSE,length(ok))
    present <- !is.na(k)
    d <- ok[present]
    p <- v[k[present]]
    res[present] <- as.character(seqnames(d))==as.character(seqnames(p)) &
        strand(d)==strand(p) & abs(start(p)-start(d)-ifelse(strand(d)=="+",s,-s))<=5
    res
})
z <- data.table(idx=as.integer(names(ok)),chrom=as.character(seqnames(ok)),center=start(ok)-1L,
           orientation=as.character(strand(ok)),ok401=shifted[[1]]&shifted[[2]],
           ok2k=Reduce("&",shifted))
base <- data.table(idx=seq_along(g),mm9_chrom=x$chrom,mm9_center=x$center)
joined <- merge(base,z,by="idx",all.x=TRUE,sort=TRUE)
stopifnot(identical(joined$idx,seq_along(g)))
print(joined[,.(n=.N,n_reciprocal=sum(!is.na(center)),n_401=sum(ok401,na.rm=TRUE),n_2k=sum(ok2k,na.rm=TRUE))])
fwrite(joined[,!"idx"],file.path(out,"mm10_frank.tsv.gz"),sep="\t",na="NA")
print(sessionInfo())
