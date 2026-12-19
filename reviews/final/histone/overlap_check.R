# reviews/final/histone/overlap_check.R
# Reconstruct the reviewer's histone and ATAC assignments with closed integer GRanges
# and compare to the records used for both the overlap and raw-count audit.
suppressPackageStartupMessages(library(GenomicRanges))
base <- file.path(Sys.getenv("RESEARCH"), "reviews")
audit <- file.path(base,"histone_overlap/comparisons")
out <- file.path(base,"final/histone")
lab <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir")
dpa <- file.path(lab,"DPA")
auto <- paste0("chr",1:19)
bed <- function(path) {
    b <- read.delim(path,header=FALSE)
    b <- b[b[,1]%in%auto,]
    GRanges(factor(b[,1],levels=auto),IRanges(b[,2]+1L,b[,3]))
}
bad <- reduce(bed(file.path(lab,"Func_annotation_v2/mm10_permutation_mask.bed")))
cons <- function(mark)bed(file.path(lab,"Func_annotation_v2/subtracted_bedfiles/consensus/Epi",
                                    paste0(mark,"_ctrl.bed")))
ac <- cons("K27ac")
tri <- cons("K27me3")
source_file <- function(key) {
    if (key=="Dev") file <- Sys.glob(file.path(dpa,"Milo/261012_Milo_K119ub_ctrl_dev_diffbind/*results_ap.txt")) else
    if (key=="GenoEarly") file <- Sys.glob(file.path(dpa,"early/250823_Bap1_early_K119ub/*results_ap.txt")) else {
        prefix <- switch(key,GenoLate="K119ub",ATAC="ATAC_allATAC",key)
        file <- file.path(Sys.getenv("REPOS"),"mariner_hi-c/peaks/diffbind",
                          paste0(prefix,"_diffbind_results_summit_appended_ap.txt"))
    }
    stopifnot(length(file)==1L)
    file
}
peaks <- function(key,geometry) {
    f <- read.delim(source_file(key))
    f$id <- seq_len(nrow(f))
    f <- f[f$Peak_Chr%in%auto,]
    a <- GRanges(factor(f$Peak_Chr,levels=auto),IRanges(f$Peak_Start,f$Peak_End))
    stopifnot(all(width(a)==f$width),!anyNA(f$FDR),!anyNA(f$Fold))
    if(geometry=="cap") {
        ok <- with(f, !is.na(Summit_Chr)&Peak_Chr==Summit_Chr & Summit_Start>=Peak_Start &
                     Summit_End<=Peak_End & Summit_End-Summit_Start==400L)
        mid <- ifelse(ok,(f$Summit_Start+f$Summit_End)%/%2L,(start(a)+end(a)+1L)%/%2L)
        j <- width(a)>10000L
        a[j] <- GRanges(factor(f$Peak_Chr[j],levels=auto),IRanges(mid[j]-5000L,width=10000L))
    } else stopifnot(geometry=="full")
    a$id <- f$id
    a$label <- ifelse(f$FDR>=.05,"other",ifelse(f$Fold>0,"up","dn"))
    a$Fold <- f$Fold
    a$FDR <- f$FDR
    a <- a[!overlapsAny(a,bad)]
    stopifnot(!anyDuplicated(a))
    a
}
reciprocal <- function(x,y) {
    h <- findOverlaps(x,y,ignore.strand=TRUE)
    i <- queryHits(h)
    j <- subjectHits(h)
    shared <- pmin(end(x)[i],end(y)[j])-pmax(start(x)[i],start(y)[j])+1L
    stopifnot(all(shared>0))
    a <- order(i,-shared,start(y)[j],end(y)[j],j)
    b <- order(j,-shared,start(x)[i],end(x)[i],i)
    mutual <- base::intersect(a[!duplicated(i[a])],b[!duplicated(j[b])])
    result <- rep(NA_integer_,length(x))
    result[i[mutual]] <- j[mutual]
    stopifnot(!anyDuplicated(na.omit(result)))
    result
}
raw <- read.delim(file.path(out,"counts.tsv.gz"))
dev <- peaks("Dev","full")
raw <- raw[raw$region=="full",]
stopifnot(all(dev$id==raw$dev_id), all(as.character(seqnames(dev))==raw$chrom), all(start(dev)==raw$start+1L),
          all(end(dev)==raw$end), all(width(dev)==raw$width), all(abs(dev$Fold-raw$Fold)<1e-10),
          all(abs(dev$FDR-raw$FDR)<1e-10),all(dev$label==raw$group))
a <- overlapsAny(dev,ac)
b <- overlapsAny(dev,tri)
context <- ifelse(a,ifelse(b,"both","ac_only"),ifelse(b,"me3_only","neither"))
stopifnot(all(context==raw$state))
members <- read.delim(file.path(audit,"membership.tsv.gz"),check.names=FALSE)
tab <- read.delim(file.path(audit,"effects.tsv"))
main <- tab[tab$geometry==ifelse(tab$series=="adult","cap","full"),]
ct <- read.delim(file.path(audit,"paired_context.tsv"))
results <- list()
status <- function(position,flag) !is.na(position)&flag
for (s in c("adult","development")) {
    shape <- if(s=="adult") "cap" else "full"
    assays <- if(s=="adult") c("GenoLate","K27ac","K27me3","ATAC") else c("Dev","GenoEarly","GenoLate")
    items <- setNames(lapply(assays,peaks,geometry=shape),assays)
    for (one in assays) for (two in setdiff(assays,one)) {
        x <- items[[one]]
        y <- items[[two]]
        hit <- overlapsAny(x,y)
        pos <- reciprocal(x,y)
        ref <- members[members$series==s & members$query==one & members$target==two,]
        stopifnot(nrow(ref)==length(x), all(x$id==ref$row), all(ref$start+1L==start(x)), all(ref$end==end(x)),
                  all(x$label==ref$label),all(as.logical(ref$measured)==hit),all(as.logical(ref$paired)==!is.na(pos)),
                  identical(as.numeric(y$id[pos]),as.numeric(ref$partner_row)))
        for (resp in c("up","dn")) {
            all_hits <- countOverlaps(x,y[y$label==resp])
            stopifnot(all(all_hits==ref[[resp]]))
            only_one <- status(pos,y$label[pos]==resp)
            for (selection in c("all","target","reciprocal")) for (dir in c("up","dn")) {
                ok <- switch(selection,all=rep(TRUE,length(x)),target=hit,reciprocal=!is.na(pos))
                target <- if (selection=="reciprocal") only_one else all_hits>0
                q <- x$label==dir
                entry <- main[main$series==s & main$query==one & main$target==two &
                              main$direction==dir & main$response==resp & main$population==selection,]
                cells <- function(idx,key) {
                    odds <- table(factor(q[idx],levels=c(TRUE,FALSE)),factor(target[idx],levels=c(TRUE,FALSE)))
                    v <- log2(odds+0.5)
                    effect <- v[1,1]+v[2,2]-v[1,2]-v[2,1]
                    stopifnot(nrow(key)==1L, key$hits==odds[1,1],key$ref_hits==odds[2,1],
                              key$n==sum(odds[1,]),key$ref_n==sum(odds[2,]),abs(effect-key$log2OR)<1e-10)
                }
                cells(ok,entry)
                if (one=="Dev" && selection=="reciprocal" && dir==resp) {
                    for (type in c("me3_only","ac_only","neither")) {
                        cells(ok & context==type,ct[ct$target==two & ct$group==type & ct$direction==dir,])
                    }
                }
                results[[length(results)+1L]] <- entry[1:11]
            }
        }
        cat(s,one,two,length(x),"query peaks,",sum(hit),"any,",sum(!is.na(pos)),"reciprocal\n")
        if (one=="Dev" && two=="GenoLate") {
            z <- data.frame(dev_id=x$id,group=x$label,state=context,adult_any=hit,adult_paired=!is.na(pos),
                            pair_id=y$id[pos],pair_label=y$label[pos],pair_logFC=y$Fold[pos])
            connection <- gzfile(file.path(out,"paired.tsv.gz"),"wt")
            write.table(z,connection,sep="\t",quote=FALSE,row.names=FALSE)
            close(connection)
        }
    }
}
z <- do.call(rbind, results)
stopifnot(nrow(z)==216L,nrow(z)==nrow(main))
write.table(z,file.path(out,"overlaps.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cat("PASS all 216 primary cell counts, 12 contextual comparisons, developmental geometry and annotations\n")
print(sessionInfo())
