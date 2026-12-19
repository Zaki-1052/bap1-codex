# reviews/paper_supplement/replay.R
# Recompute the 32 archived cells with the lab's own ls_test using an independent BED loader.
args <- commandArgs(trailingOnly=TRUE)
paper <- args[[1]]
overlap <- args[[2]]
study <- file.path(overlap,"runs/261105_P13_HM_in_cmpt")
suppressPackageStartupMessages(library(GenomicRanges))
print(sessionInfo())
read_bed <- function(path) {
  d <- read.delim(path,header=FALSE)[,1:3]
  d <- d[d$V1 %in% paste0("chr",1:19),]
  stopifnot(all(d$V2 >= 0),all(d$V3>d$V2))
  GRanges(d$V1,IRanges(start=d$V2+1L,end=d$V3))
}
mask <- reduce(read_bed(file.path(paper,"reference/masks/mm10_permutation_mask.bed")))
load <- function(name) {
  x <- read_bed(file.path(study,"beds",paste0(name,".bed")))
  x[!overlapsAny(x,mask)]
}
load_list <- function(names) setNames(lapply(names,load),names)
# Run only the test definition and the clip constant. Do not run the driver's output writers.
src <- parse(file.path(overlap,"label_shuffle.R"))
for (expr in as.list(src)) {
  if (is.call(expr) && identical(expr[[1]],quote(`<-`)) &&
      as.character(expr[[2]]) %in% c("CLIP","ls_test")) eval(expr)
}
stopifnot(is.function(ls_test), CLIP == 10)
B <- load_list(c("A_cmpt_P13","B_cmpt_P13","PC1_up_P13","PC1_down_P13"))
rows <- lapply(c("K27ac","K27me3","K119ub","DEG"),function(assay) {
  A <- load_list(paste0(assay,c("_up","_down")))
  U <- load(paste0(assay,if (assay=="DEG") "_all" else "_consensus"))
  print(data.frame(query=names(A),hits=sapply(A,function(a)sum(overlapsAny(a,U))),
                   n=as.integer(lengths(A)),N=length(U)))
  ls_test(A,B,U,ntimes=1000000L)
})
d <- do.call(rbind,rows)
old <- read.csv(file.path(study,"P13_HM_in_cmpt_fullpeak/P13_HM_in_cmpt_fullpeak_combined_results.csv"))
stopifnot(nrow(d)==32L,isTRUE(all.equal(old,d,tolerance=1e-12,check.attributes=FALSE)))
write.table(old, file.path(args[[3]], "archive.tsv"), quote=FALSE, sep="\t", row.names=FALSE)
cat("The 32 rows match all 14 archived columns. Maximum absolute p_perm and padj differences",
    max(abs(d$p_perm-old$p_perm)),max(abs(d$padj-old$padj)),"\n")
