#!/usr/bin/env Rscript
# investigations/state_mixture/code/cell_profiles.R
# Give each selected reference nucleus its assigned weight before aggregating peaks.
suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
  library(Matrix)
})
setDTthreads(1L)
print(sessionInfo())
root <- Sys.getenv("WORK")
dest <- Sys.getenv("SB")
src <- file.path(root,"downloads","lineage")
old <- file.path(root,"retained","lineage")
groups <- fread("results/states.tsv")
ids <- read.delim(gzfile("results/cell_contributions.tsv.gz"),stringsAsFactors=FALSE,check.names=FALSE)
wkeys <- grep("^w_",names(ids),value=TRUE)
anchor <- fread("results/anchor_order.tsv")$order + 1L
stopifnot(length(anchor)==50091L, !anyDuplicated(anchor))
x <- readRDS(file.path(src,"Mouse_Cereb_ATAC_CREs_SE.rds"))
m <- assay(x,1)
stopifnot(is(m,"dgCMatrix"), ncol(m)==91922L, nrow(m)==261642L)
stopifnot(identical(colnames(m)[ids$column],ids$Cell))
peak_id <- fread(file.path(src,"Mouse_Cereb_ATAC_CRE_info.txt"),select="peak")$peak
stopifnot(identical(rownames(m),peak_id))
use <- rep(FALSE,nrow(m))
use[anchor] <- TRUE
infile <- file(file.path(old,"counts.i4"), open="rb")
outfile <- file(file.path(dest,"cell_profiles.f8.part"),open="wb")
meta <- list()
depth <- integer(nrow(ids))
set.seed(44923)
for(g in seq_len(nrow(groups))){
    obj <- groups[g]
    ii <- which(ids$key_id==obj$key_id)
    d <- ids[ii,]
    weights <- as.matrix(d[,wkeys])
    weights <- weights[,colSums(weights)>0,drop=FALSE]
    stopifnot(nrow(d)==obj$n, min(weights)>=0, max(abs(colSums(weights)-1))<1e-8)
    full <- integer(nrow(m))
    weighted <- matrix(0.,nrow(m),ncol(weights))
    for(j in seq_len(nrow(d))){
        k <- d$column[j]
        nz <- (m@p[k]+1L):m@p[k+1L]
        at <- m@i[nz]+1L
        stopifnot(!anyDuplicated(at))
        v <- m@x[nz]
        total <- sum(v[use[at]])
        stopifnot(total>0)
        depth[ii[j]] <- as.integer(total)
        full[at] <- full[at]+as.integer(v)
        for(w in which(weights[j,]>0.)){
            weighted[at,w] <- weighted[at,w]+v*(weights[j,w]/total)
        }
    }
    seek(infile,where=as.numeric(obj$row)*nrow(m)*4,origin="start")
    ref <- readBin(infile,what=integer(),n=nrow(m),size=4L,endian="little")
    stopifnot(identical(ref,full),sum(depth[ii])==obj$anchor_signal)
    # Independent sparse multiplication on a random cell sample checks scale and column order.
    sample_rows <- sample(seq_len(nrow(d)),min(64L,nrow(d)))
    mm <- m[,d$column[sample_rows],drop=FALSE]
    stopifnot(all(Matrix::colSums(mm[anchor,,drop=FALSE])==depth[ii[sample_rows]]))
    check <- as.matrix(mm %*% (weights[sample_rows,,drop=FALSE]/depth[ii[sample_rows]]))
    stopifnot(all(check<=weighted+1.e-10))
    for(j in seq_len(ncol(weights))){
        v <- weighted[,j]
        stopifnot(all(is.finite(v)), all(v>=0),abs(sum(v[anchor])-1)<1e-8)
        writeBin(as.double(v*length(anchor)),outfile,size=8L,endian="little")
        meta[[length(meta)+1L]] <- data.table(key_id=obj$key_id,level=obj$state,Sex=obj$Sex,
                                  rule=sub("^w_","",colnames(weights)[j]),n=nrow(d),
                                  active=sum(weights[,j]>0),min_count=min(depth[ii]),
                                  median_count=median(depth[ii]),max_count=max(depth[ii]))
    }
    cat(obj$key_id,nrow(d),ncol(weights),min(depth[ii]),"\n")
    if(g%%4L==0L)print(gc())
}
close(infile)
close(outfile)
stopifnot(file.rename(file.path(dest,"cell_profiles.f8.part"),file.path(dest,"cell_profiles.f8")))
stopifnot(all(depth>0))
fwrite(rbindlist(meta),"results/cell_profiles.tsv",sep="\t",quote=FALSE)
fwrite(data.table(column=ids$column,anchor_count=depth),"results/anchor_counts.tsv",sep="\t",quote=FALSE)
cat("Exact unweighted totals, anchor weights and sampled depth checks verified.\n")
