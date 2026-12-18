# investigations/development/code/map_anchors.R
# Map mm10 anchor positions to mm9 and back, preserving a single base and checking local collinearity.
suppressPackageStartupMessages({
    library(rtracklayer)
    library(data.table)
})
setDTthreads(2L)
out <- file.path(Sys.getenv("RESEARCH"),"investigations/development/results")
reg <- file.path(Sys.getenv("RESEARCH"),"results/core")
ref <- file.path(Sys.getenv("WORK"),"reference_data")
mm9 <- import.chain(file.path(ref,"mm10ToMm9.over.chain"))
mm10 <- import.chain(file.path(ref,"mm9ToMm10.over.chain"))
one <- function(x,chain) {
    g <- GRanges(x$chrom,IRanges(x$center+1L,width=1L),strand=x$strand)
    m <- liftOver(g,chain)
    ok <- which(lengths(m)==1L)
    y <- unlist(m[ok],use.names=FALSE)
    stopifnot(all(width(y)==1L))
    data.table(orig=x$orig[ok],chrom=as.character(seqnames(y)),center=start(y)-1L,strand=as.character(strand(y)))
}
a <- rbindlist(lapply(c("atac","ub","ac","me3","ring","genes"),function(k) {
    d <- read.delim(gzfile(file.path(reg,paste0(k,".tsv.gz"))),stringsAsFactors=FALSE)
    if(k=="genes") d$center <- d$tss
    dt <- data.table(assay=k,row=seq_len(nrow(d))-1L,chrom=d$chrom,center=as.integer(d$center),strand="+")
    if("valid_summit" %in% names(d)) dt <- dt[as.logical(d$valid_summit)]
    dt
}))
a[,orig:=.I]
b <- one(a,mm9)
c <- one(b,mm10)
ok <- with(c,chrom==a$chrom[orig] & center==a$center[orig] & strand==a$strand[orig])
b <- b[orig%in%c$orig[ok]]
stopifnot(!anyDuplicated(b$orig))
lst <- list()
for (i in c(-200L,200L,-1000L,1000L)) {
    q <- copy(a)
    q[,center:=center+i]
    v <- one(q,mm9)
    j <- match(b$orig,v$orig)
    lst[[as.character(i)]] <- !is.na(j) & v$chrom[j]==b$chrom & v$strand[j]==b$strand &
        abs(v$center[j]-b$center-i*ifelse(b$strand=="+",1,-1))<=5
}
b[,ok401:=lst[["-200"]]&lst[["200"]]]
b[,ok2k:=ok401 & lst[["-1000"]]&lst[["1000"]]]
setnames(b,c("chrom","center","strand"),c("mm9_chrom","mm9_center","mm9_strand"))
z <- merge(a,b,by="orig",all.x=TRUE)
stopifnot(nrow(z)==nrow(a))
print(z[,.(n=.N,unique_reciprocal=sum(!is.na(mm9_center)),collinear401=sum(ok401,na.rm=TRUE),
            collinear2k=sum(ok2k,na.rm=TRUE)),by=assay])
fwrite(z[,!"orig"],file.path(out,"mm9_coordinates.tsv.gz"),sep="\t",na="NA")
print(sessionInfo())
