# paper/order.R
# At fixed seed, test whether importing the input in the source chromosome order restores the first replay exactly.
suppressPackageStartupMessages({library(GenomicRanges);library(GenomeInfoDb);library(regioneR)})
here <- commandArgs(trailingOnly=TRUE)[1L]
src <- readLines(file.path(here, "regioneReloaded.R.txt"))
stopifnot(grepl("^read_bed_mm10 <- function",src[154]),src[180]=="}")
eval(parse(text=src[154:180]))
AUTOSOMES <- paste0("chr",1:19)
MASK_MM10 <- reduce(read_bed_mm10(file.path(here,"mm10_permutation_mask.bed"),FALSE))
read_orig <- function(s) read_bed_mm10(file.path(here,paste0(s,".bed")))
four <- reduce(do.call(c,lapply(paste0(c("K27ac","K27me3","K119ub","ATAC"),"_consensus"),read_orig)))
q <- read_orig("K27ac_up")
cat("Space",seqlevels(four),"\nQuery",seqlevels(q),"\n")
# Keep all coordinates and change only sequence order to the numerical convention of check.R.
order_numeric <- function(g) {
    seqlevels(g) <- AUTOSOMES
    sort(g)
}
A <- list(original=q,numeric=order_numeric(q))
G <- list(original=four,numeric=order_numeric(four))
for (u in list(A,G)) stopifnot(identical(sort(as.character(u[[1]])),sort(as.character(u[[2]]))))
for (k in names(A)) {
    sp <- G[[k]]
    d <- data.frame(chr=as.character(seqnames(sp)),start=start(sp),end=end(sp))
    set.seed(42L)
    counts <- replicate(12,{
        r <- randomizeRegions(A[[k]],genome=d)
        sum(overlapsAny(r,sp,type="within"))
    })
    print(counts)
    cat(k,"inside",sum(counts),"of",12*length(q),"\n")
    stopifnot(sum(counts) == if(k=="original")1409L else 1444L)
}
cat("PASS. At fixed input coordinates and seed, changing only order recovers both simulations.\n")
