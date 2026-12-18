#!/usr/bin/env Rscript
# investigations/lineage/reference_matrix.R
# Verify the public SummarizedExperiment against both annotation tables and aggregate by source.
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(Matrix)
    library(data.table)
})
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
src <- args[1]
dest <- args[2]
dir.create(dest, recursive=TRUE, showWarnings=FALSE)
setDTthreads(1L)
print(sessionInfo())
peaks <- fread(file.path(src, "Mouse_Cereb_ATAC_CRE_info.txt"), na.strings="NA", check.names=FALSE)
cells <- fread(file.path(src, "Mouse_Cereb_ATAC_Cell_info.txt"), na.strings="NA", check.names=FALSE)
y <- readRDS(file.path(src, "Mouse_Cereb_ATAC_CREs_SE.rds"))
print(y)
print(names(rowData(y)))
print(names(colData(y)))
print(assayNames(y))
print(head(rownames(y)))
print(head(colnames(y)))
print(dim(y))
print(object.size(y), units="Gb")
if (inherits(y,"RangedSummarizedExperiment")) {
    print(head(rowRanges(y)))
}
stopifnot(nrow(y)==nrow(peaks),ncol(y)==nrow(cells),nrow(peaks)==261642)
m <- assay(y,1)
print(class(m))
print(m[1:10,1:3])
cat("Matching names",identical(rownames(m),peaks$peak),identical(colnames(m),cells$Cell),"\n")
if (is(m,"sparseMatrix")) {
    print(length(m@x))
    print(range(m@x))
    print(summary(Matrix::colSums(m)))
}
stopifnot(identical(rownames(m),peaks$peak), identical(colnames(m),cells$Cell))
stopifnot(is(m,"sparseMatrix"),all(is.finite(m@x)),min(m@x)>=0)
# Keep groups per library including minor classes for later diagnostics.
id <- paste(cells$Lib,cells$Cell_type,sep=":")
lev <- sort(unique(id))
meta <- cells[,.(n=.N,depth=sum(nFrags),TSS=mean(TSSEnrichment),average_pseudotime=mean(Pseudotime_GC)),
                by=.(Lib,Cell_type,Cell_type_description,Dev_stage,Sex)]
meta[,key_id:=paste(Lib,Cell_type,sep=":")]
meta <- meta[match(lev,key_id)]
stopifnot(nrow(meta)==length(lev),identical(meta$key_id,lev))
cat("Summing",length(lev),"type by sample sets\n")
design <- sparseMatrix(i=seq_along(id),j=match(id,lev),x=1,dims=c(length(id),length(lev)))
z <- as.matrix(m %*% design)
colnames(z) <- lev
cell_totals <- Matrix::colSums(m)
stopifnot(all(colSums(z)==tapply(cell_totals,factor(id,levels=lev),sum)),
          all(rowSums(z)==Matrix::rowSums(m)),!anyNA(z),min(z)>=0,all(z==round(z)))
meta[,access_counts:=colSums(z)]
cat("count range",range(z),"library size quantiles",quantile(meta$access_counts),"\n")
fwrite(meta,file.path(dest,"samples.tsv"),sep="\t",na="NA",quote=FALSE)
# Column-major output makes sample k contiguous; Python reads [sample,peak].
stopifnot(max(z)<=.Machine$integer.max)
writeBin(as.integer(z),file.path(dest,"counts.i4"),size=4,endian="little")
# Verify a collection of rows without sparse multiplication.
set.seed(86334)
for(k in sample(seq_along(lev),25)){
    pp <- sample.int(nrow(m),200)
    v <- Matrix::rowSums(m[pp,id==lev[k],drop=FALSE])
    stopifnot(all(v==z[pp,k]))
}
cat("Validated against 5000 direct sums\n")
