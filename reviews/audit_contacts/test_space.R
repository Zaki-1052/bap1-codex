# reviews/audit_contacts/test_space.R
# Validate the stated pooled four-mark null on original Fig 2E inputs.
suppressPackageStartupMessages({
    library(regioneR)
    library(GenomicRanges)
    library(GenomeInfoDb)
})
print(sessionInfo())
ns <- asNamespace("regioneR")
for (f in c("getGenomeAndMask","getGenome","randomizeFastWithNoOverlappingControl"))
    if (exists(f,ns)) { cat(f, "\n"); print(get(f,ns)) }
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
overlap <- file.path(lab,"workdir/overlap")
run <- file.path(overlap,"runs/261101_HM_in_loops")
# Load just the BED-to-GRanges function. Skip source's setwd, package setup and interactive driver.
src <- readLines(file.path(overlap,"regioneReloaded.R"))
stopifnot(grepl("^read_bed_mm10 <- function",src[154]), src[180]=="}")
eval(parse(text=src[154:180]))
AUTOSOMES <- paste0("chr",1:19)
MASK_MM10 <- reduce(read_bed_mm10(file.path(lab,"workdir/Func_annotation_v2/mm10_permutation_mask.bed"), FALSE))
bed <- function(n) read_bed_mm10(file.path(run,"beds",paste0(n,".bed")))
pool <- reduce(do.call(c,lapply(paste0(c("K27ac","K27me3","K119ub","ATAC"),"_consensus"),bed)))
GDF <- data.frame(chr=as.character(seqnames(pool)),start=start(pool),end=end(pool))
cat("n intervals",length(pool),"pooled bp",sum(as.numeric(width(pool))),"\n")
q <- bed("K27ac_up")
lo <- bed("loops_down")
stopifnot(length(q)==4994, numOverlaps(q,lo,count.once=TRUE)==259)
describe <- function(r) c(n=length(r),overlap=sum(overlapsAny(r,pool)),inside=sum(overlapsAny(r,pool,type="within")),
                         mask=sum(overlapsAny(r,MASK_MM10)),loops=numOverlaps(r,lo,count.once=TRUE))
print(describe(q))
set.seed(42L)
draw <- replicate(12,{
    r <- randomizeRegions(q,genome=GDF)
    stopifnot(identical(sort(width(r)),sort(width(q))))
    describe(r)
})
print(draw)
print(rowMeans(draw))
write.table(t(draw),commandArgs(trailingOnly=TRUE)[[1]],sep="\t",row.names=FALSE,quote=FALSE)
