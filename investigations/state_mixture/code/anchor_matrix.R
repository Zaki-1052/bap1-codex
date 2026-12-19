#!/usr/bin/env Rscript
# investigations/state_mixture/code/anchor_matrix.R
# Extract a small sparse matrix for precision checks on differentiating cells.
suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
  library(Matrix)
})
setDTthreads(1L)
print(sessionInfo())
set.seed(48139)
src <- file.path(Sys.getenv("WORK"),"downloads","lineage")
dest <- Sys.getenv("SB")
design <- read.delim(gzfile("results/cell_contributions.tsv.gz"),stringsAsFactors=FALSE,check.names=FALSE)
where <- which(design$state %in% c("P04diff","P07diff","P14diff"))
d <- design[where,]
p <- fread("results/anchor_order.tsv")$order + 1L
counts <- fread("results/anchor_counts.tsv")
stopifnot(nrow(d)==4437L,length(p)==50091L,all(counts$column==design$column))
x <- readRDS(file.path(src,"Mouse_Cereb_ATAC_CREs_SE.rds"))
m <- assay(x,1)
stopifnot(is(m,"dgCMatrix"),identical(colnames(m)[d$column],d$Cell))
# Select columns first to avoid indexing a second copy of the entire atlas.
z <- m[,d$column,drop=FALSE]
q <- z[p,,drop=FALSE]
stopifnot(identical(rownames(q),rownames(m)[p]),identical(colnames(q),d$Cell))
stopifnot(all(Matrix::colSums(q)==counts$anchor_count[where]))
stopifnot(identical(dim(q),c(50091L,4437L)),max(q@x)<=5,min(q@x)>=1)
for(j in sample(seq_len(ncol(q)),50L)){
    v <- sample(seq_len(nrow(q)),100L)
    stopifnot(all(as.numeric(m[p[v],d$column[j]])==as.numeric(q[v,j])))
}
writeBin(q@p,file.path(dest,"diff_indptr.i4"),size=4L,endian="little")
writeBin(q@i,file.path(dest,"diff_row.i4"),size=4L,endian="little")
writeBin(as.raw(q@x),file.path(dest,"diff_values.u1"))
cat("Verified all column sums and 5,000 entries. Shape and stored entries",dim(q),length(q@x),"\n")
print(gc())
