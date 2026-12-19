# reviews/audit_contacts/refit.R
# Keep native resolution, count matrix, TMM and model fixed. Vary how a loop is chosen.
suppressPackageStartupMessages({library(edgeR); library(data.table); library(GenomicRanges)})
setDTthreads(1L)
set.seed(42021)
print(sessionInfo())
lab <- Sys.getenv('LAB_RS','/data2/rs_256')
out <- commandArgs(trailingOnly=TRUE)[1]
bed <- function(path,shift=1L) {
    x <- fread(path,header=FALSE)
    GRanges(x$V1,IRanges(x$V2+shift,x$V3))
}
mask1 <- file.path(Sys.getenv("REPOS"),"mariner_hi-c/tads/cre_artifact_blacklist.bed")
mask2 <- file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed")
print(tools::md5sum(c(mask1,mask2)))
bl <- bed(mask2)
keep <- function(d,reproduce) {
    shift <- if (reproduce) 0L else 1L
    mask <- reduce(c(bl,bed(mask1,shift)))
    clean <- function(chr,start,end) !overlapsAny(GRanges(chr, IRanges(start+shift,end)),mask)
    clean(d$chr1,d$start1,d$end1) & clean(d$chr2,d$start2,d$end2)
}
sample.names <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
grp <- factor(rep(c("ctrl","mut"),each=3),levels=c("ctrl","mut"))
design <- model.matrix(~grp)
methods <- c("historical","finest","singleton","all")
summary.rows <- list()
for(tp in c("adult","P13")) {
    result <- list()
    ref <- fread(file.path(lab,sprintf("hic/cool/diffhic/diffhic_troubleshoot/results/diffhic_3x3_loops_%s.tsv",tp)))
    for(k in c(5L,10L,25L)){
        readfile <- file.path(out,sprintf("%s_%dkb_observed.tsv.gz",tp,k))
        cat("Raw data",readfile,"\n")
        x <- fread(cmd=paste("gzip -cd",shQuote(readfile)))
        stopifnot(all(x$resolution==k*1000L),all(x$age==tp),!anyNA(x$cluster),
                  all(x$chr1==x$chr2),all(x$chr1 %in% paste0("chr",1:19)))
        hist <- keep(x,TRUE)
        revised <- keep(x,FALSE)
        cat("Different mask flags after BED conversion",sum(hist!=revised),"\n")
        for (method in methods) {
            selected <- switch(method,historical=x$historical,finest=x$finest,singleton=x$n==1L,all=rep(TRUE,nrow(x)))
            eligible <- if(method=="historical") hist else revised
            z <- x[selected&eligible][order(cluster,start1,start2)]
            counts <- as.matrix(z[,..sample.names])
            stopifnot(all(counts>=0),all(round(counts)==counts))
            y <- DGEList(counts,group=grp)
            active <- filterByExpr(y,group=grp)
            y <- calcNormFactors(y[active,,keep.lib.sizes=FALSE],method="TMM")
            y <- estimateDisp(y,design,robust=TRUE)
            fit <- glmQLFit(y,design,robust=TRUE)
            res <- topTags(glmQLFTest(fit,coef=2),n=Inf,sort.by="none")$table
            zz <- cbind(z[active],res)
            zz[,rule:=method]
            zz[,direction:=ifelse(FDR>=.05,"non_significant",ifelse(logFC>0,"up_in_mutant","down_in_mutant"))]
            if(method=="historical"){
                saved <- ref[resolution==k*1000L]
                stopifnot(nrow(zz)==nrow(saved))
                for (nm in c("chr1","start1","end1","chr2","start2","end2","resolution","direction"))
                    stopifnot(all(zz[[nm]]==saved[[nm]]))
                for(nm in c("logFC","PValue","FDR")){
                    err <- max(abs(zz[[nm]]-saved[[nm]]))
                    cat("Largest error vs lab",tp,k,nm,err,"\n")
                    stopifnot(err<1e-9)
                }
            }
            row <- data.table(age=tp,kb=k,rule=method,n_selected=sum(selected),n_mask=sum(selected&!eligible),
                              low=sum(!active),n_test=nrow(zz),up=sum(zz$direction=="up_in_mutant"),
                              down=sum(zz$direction=="down_in_mutant"),bcv=sqrt(y$common.dispersion))
            print(row)
            summary.rows[[length(summary.rows)+1L]] <- row
            result[[length(result)+1L]] <- zz
        }
    }
    res <- rbindlist(result)
    stopifnot(!anyDuplicated(res[rule!="all",.(rule,cluster)]))
    res[,bh_age:=p.adjust(PValue,"BH"),by=rule]
    # Conservative within-cluster choice followed by one BH family per age.
    # This does not assume tests within a connected component are independent.
    v <- res[rule=="all"]
    v[,tested_members:=.N,by=cluster]
    representative <- v[order(PValue,resolution,start1,start2)][!duplicated(cluster)]
    representative[,cluster_p:=pmin(1,tested_members*PValue)]
    representative[,cluster_q:=p.adjust(cluster_p,method="BH")]
    representative[,cluster_direction:=ifelse(cluster_q>=.05,"non_significant",ifelse(logFC>0,"up_in_mutant","down_in_mutant"))]
    print(representative[, .N,by=cluster_direction])
    fwrite(representative,file.path(out,paste0(tp,"_cluster.tsv.gz")),sep="\t")
    fwrite(res,file.path(out,paste0(tp,"_refits.tsv.gz")),sep="\t")
}
fwrite(rbindlist(summary.rows),file.path(out,"refit_summary.tsv"),sep="\t")
cat("PASS\n")
