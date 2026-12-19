# paper/check.R
# Reproduce the two spot checks with GenomicRanges and regioneR. No writes.
# Rscript --vanilla check.R sources
# Supply a directory with the same BED basenames and mask for a later version.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
here <- args[[1]]
suppressPackageStartupMessages({library(GenomicRanges); library(regioneR)})
cat("R",R.version.string,"GenomicRanges",as.character(packageVersion("GenomicRanges")),
    "regioneR",as.character(packageVersion("regioneR")),"\n")
read_raw <- function(name) {
    x <- read.delim(file.path(here,paste0(name,".bed")),header=FALSE)
    x <- x[x[[1]] %in% paste0("chr",1:19),]
    stopifnot(nrow(x)>0L, all(x[[2]]>=0L), all(x[[3]]>x[[2]]))
    sort(GRanges(factor(x[[1]],levels=paste0("chr",1:19)),IRanges(x[[2]]+1L,x[[3]])))
}
mask <- reduce(read_raw("mm10_permutation_mask"))
bed <- function(s) {
    d <- read_raw(s)
    d[!overlapsAny(d,mask)]
}
overlap <- function(a, b) sum(overlapsAny(a,b))
inside <- function(a, b) overlapsAny(a,b,type="within")
for (mark in c("ATAC","K119ub","K27ac","loops")) {
    x <- bed(paste0(mark,"_up"))
    bg <- bed(paste0(mark,if (mark=="loops") "_all" else "_consensus"))
    cat(mark,"gains",length(x),"universe",length(bg),"zero overlap",length(x)-overlap(x,bg),
        "identical ranges",sum(overlapsAny(x,bg,type="equal")),"\n")
}
query <- bed("K27ac_up")
target <- bed("loops_up")
sets <- lapply(paste0(c("K27ac","K27me3","K119ub","ATAC"),"_consensus"),bed)
four <- reduce(do.call(c,sets))
ac <- reduce(sets[[1]])
cat("Pooled",length(four),"intervals spanning",sum(width(four)),"bases.\n")
cat("Before randomization",length(query),"query regions,",overlap(query,target),"touch gained anchors,",
    sum(inside(query,four)),"inside pooled space.\n")
# This is the call made by the archived script. A corrected function should keep all intervals inside four.
gdf <- data.frame(chr=as.character(seqnames(four)),start=start(four),end=end(four))
set.seed(42L)
draws <- replicate(12,{
    r <- regioneR::randomizeRegions(query,genome=gdf)
    stopifnot(identical(sort(width(r)),sort(width(query))))
    c(total=length(r),whole=sum(inside(r,four)),touch=overlap(r,four),masked=overlap(r,mask),hits=overlap(r,target))
})
print(draws)
print(rowSums(draws))
if (any(draws["whole",]!=draws["total",])) cat("The archived call does not enforce the requested footprint.\n")
# Calculate the hit count distribution under independent placements. For each width, count all usable starts
# by a cumulative sum from LONGEST to shortest run, then subtract the starts missing the target.
opportunities <- function(x, widths) {
    hist <- tabulate(width(x),nbins=max(c(widths,width(x))))
    rev(cumsum(cumsum(rev(as.numeric(hist)))))[widths]
}
chance <- function(q, space, within_chr=FALSE) {
    allowed <- reduce(space)
    miss <- setdiff(allowed,target)
    if (within_chr) {
        prob <- sapply(seq_len(19),function(i) {
            chr <- paste0("chr",i)
            w <- width(q[seqnames(q)==chr])
            a <- opportunities(allowed[seqnames(allowed)==chr],w)
            b <- opportunities(miss[seqnames(miss)==chr],w)
            stopifnot(all(a>0),all(b<=a))
            1-b/a
        },simplify=FALSE)
        return(unlist(prob))
    }
    a <- opportunities(allowed,width(q))
    b <- opportunities(miss,width(q))
    stopifnot(all(a>0),all(b<=a))
    1-b/a
}
interval <- function(p) {
    # Bernoulli generating polynomial, without asymptotic tails or simulation.
    mass <- 1
    for (v in p) mass <- c(mass*(1-v),0)+c(0,mass*v)
    stopifnot(abs(1-sum(mass))<1e-10,abs(sum((seq_along(mass)-1)*mass)-sum(p))<1e-7)
    c(sum(cumsum(mass)<.025),sum(cumsum(mass)<.975))
}
common <- query[inside(query,ac) & inside(query,four)]
for (model in c("four_all","four_common","ac_common")) for (by_chr in c(FALSE,TRUE)) {
    q <- if (model=="four_all") query[inside(query,four)] else common
    z <- if (model=="ac_common") ac else four
    p <- chance(q,z,by_chr)
    stopifnot(length(q)==length(p))
    cat(sprintf("%s condition_on_chromosome=%s n=%d hits=%d expected=%.8f model_95pct=%s\n",
                model,by_chr,length(q),overlap(q,target),sum(p),paste(interval(p),collapse="-")))
}
cat("Done. Model ranges describe placements of these widths, not variation across animals.\n")
