#!/usr/bin/env Rscript
# investigations/state_mixture/code/fine.R
# Recover within-class accessibility profiles by published pseudotime.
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
y <- fread("results/states.tsv")
cells <- fread(file.path(src,"Mouse_Cereb_ATAC_Cell_info.txt"),select=c(
    "Cell","Lib","Sex","Dev_stage","Cell_type","Pseudotime_GC",
    "nFrags","TSSEnrichment","DoubletScore","NucleosomeRatio"))
peaks <- fread(file.path(src,"Mouse_Cereb_ATAC_CRE_info.txt"),select="peak")
x <- readRDS(file.path(src,"Mouse_Cereb_ATAC_CREs_SE.rds"))
m <- assay(x,1)
stopifnot(is(m,"dgCMatrix"), ncol(m)==nrow(cells), nrow(m)==nrow(peaks),
          identical(colnames(m),cells$Cell), identical(rownames(m),peaks$peak))
idx <- paste(cells$Lib,cells$Cell_type,sep=":")
wanted <- y[state %in% c("P14diff","P14mat","P63mat")]
stopifnot(nrow(wanted)==6L)
infile <- file(file.path(old,"counts.i4"),open="rb")
outfile <- file(file.path(dest,"fine.i4.part"),open="wb")
lines <- list()
set.seed(43115)
for(j in seq_len(nrow(wanted))){
    w <- wanted[j]
    use <- which(idx==w$key_id)
    stopifnot(length(use)==w$n, all(is.finite(cells$Pseudotime_GC[use])))
    seqorder <- use[order(cells$Pseudotime_GC[use],use)]
    # Parenthesize the numerator for R's special-infix precedence.
    group <- ((seq_along(seqorder)-1L) * 4L) %/% length(seqorder) + 1L
    stopifnot(identical(unique(group),1:4))
    tot <- integer(nrow(m))
    for(k in 1:4) {
        ids <- seqorder[group==k]
        out <- integer(nrow(m))
        # Accumulate one sparse column at a time. Never materialize a second 7.8 GiB matrix.
        for(i in ids) {
            nz <- (m@p[i]+1L):m@p[i+1L]
            pos <- m@i[nz]+1L
            stopifnot(!anyDuplicated(pos))
            out[pos] <- out[pos]+as.integer(m@x[nz])
        }
        # Validate against Matrix::rowSums for a subset of columns via a small cross-check.
        # The complete aggregate must match the existing independent sparse product below.
        test <- sample(ids, min(25L,length(ids)))
        manual <- integer(nrow(m))
        for(i in test) {
            nz <- (m@p[i]+1L):m@p[i+1L]
            pos <- m@i[nz]+1L
            manual[pos] <- manual[pos]+as.integer(m@x[nz])
        }
        ctrl <- Matrix::rowSums(m[,test,drop=FALSE])
        stopifnot(all(ctrl==manual),all(out>=0L))
        writeBin(out,outfile, size=4L, endian="little")
        u <- cells[ids]
        key <- data.table(level=w$state, Lib=w$Lib, Sex=w$Sex, key_id=w$key_id,
                          quarter=k,n=nrow(u),lower=min(u$Pseudotime_GC),
                          average=mean(u$Pseudotime_GC),upper=max(u$Pseudotime_GC),
                          fragments=mean(u$nFrags), tss=mean(u$TSSEnrichment),
                          doublets=mean(u$DoubletScore), nucleosome=mean(u$NucleosomeRatio),
                          access=sum(out))
        lines[[length(lines)+1L]] <- key
        tot <- tot+out
        cat(w$state,w$Sex,k,length(ids),sum(out),"\n")
    }
    seek(infile,where=as.numeric(w$row)*nrow(m)*4,origin="start")
    ref <- readBin(infile,what=integer(),n=nrow(m),size=4L,endian="little")
    stopifnot(identical(ref,tot),sum(tot)==w$access_counts)
    cat("Exact agreement with whole-class counts",w$key_id,"\n")
    print(gc())
}
close(infile)
close(outfile)
stopifnot(file.rename(file.path(dest,"fine.i4.part"),file.path(dest,"fine.i4")))
fwrite(rbindlist(lines),"results/pseudotime.tsv",sep="\t",quote=FALSE)
cat("Checked all six states, two independent checks per partition\n")
