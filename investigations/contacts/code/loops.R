# investigations/contacts/code/loops.R
# Independent reconstruction from saved 5 x 5 raw native windows. Test whether
# TMM can reproduce the Fig. 2 tables to numerical accuracy at each resolution.
suppressPackageStartupMessages({library(edgeR); library(data.table); library(GenomicRanges)})
setDTthreads(1)
set.seed(42021)
print(sessionInfo())
for (pkg in c("data.table","edgeR","limma","mariner","statmod"))
    print(c(pkg,as.character(packageVersion(pkg)),find.package(pkg)))
lab <- Sys.getenv("LAB_RS")
base <- file.path(Sys.getenv("DIFFHIC_DATA", file.path(lab, "hic/cool/diffhic/diffhic_troubleshoot")), "results")
out <- file.path(Sys.getenv("CONTACTS"),"results")
mask <- fread(file.path(Sys.getenv("REPOS"), "mariner_hi-c/tads/cre_artifact_blacklist.bed"),header=FALSE)
bl <- fread(file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed"),header=FALSE)
# Here copy the historical GRanges conventions exactly, including where it
# uses raw BED starts in an inclusive interval. New analyses use half-open BED.
bad <- reduce(c(GRanges(mask$V1,IRanges(mask$V2,mask$V3)),GRanges(bl$V1,IRanges(bl$V2+1L,bl$V3))))
clean <- function(chr, start, end) chr %in% paste0("chr",1:19) &
    !overlapsAny(GRanges(chr,IRanges(start,end)),bad)
labels <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
grp <- factor(sub("_M[1-3]$","",labels),levels=c("ctrl","mut"))
design <- model.matrix(~grp)
outcomes <- list()
for(age in c("adult","P13")){
    prefix <- if(age=="adult") "" else "P13_"
    ref <- fread(file.path(base,paste0("diffhic_3x3_loops_",age,".tsv")))
    for(k in c(5L,10L,25L)){
        input <- file.path(base,sprintf("%sraw_5x5_native_%dkb.rds",prefix,k))
        print(input)
        x <- readRDS(input)
        stopifnot(identical(labels,x$reps), x$res==k*1000L, dim(x$arr)[4]==6)
        b <- as.data.table(x$loops)
        setnames(b,c("seqnames1","seqnames2"),c("chr1","chr2"))
        b[,chr1:=as.character(chr1)]
        b[,chr2:=as.character(chr2)]
        take <- b[,clean(chr1,start1,end1) & clean(chr2,start2,end2)]
        raw <- x$arr[2:4,2:4,,,drop=FALSE]
        nmissing <- sum(is.na(raw))
        counts <- matrix(colSums(matrix(raw,nrow=9),na.rm=TRUE),ncol=6,dimnames=list(NULL,labels))
        stopifnot(all(counts>=0), all(counts==round(counts)))
        y <- DGEList(counts[take,],group=grp)
        keep <- filterByExpr(y,group=grp)
        b <- b[take][keep]
        y <- y[keep,,keep.lib.sizes=FALSE]
        y <- calcNormFactors(y,method="TMM")
        y <- estimateDisp(y,design,robust=TRUE)
        fit <- glmQLFit(y,design,robust=TRUE)
        res <- topTags(glmQLFTest(fit,coef=2),n=Inf,sort.by="none")$table
        target <- ref[resolution==k*1000L]
        stopifnot(nrow(target)==nrow(res), all(vapply(names(b),function(nm) all(b[[nm]]==target[[nm]]),logical(1))))
        metrics <- data.table(age=age,res_kb=k,n_input=nrow(counts),n_missing_pixels=nmissing,
              n_masked=sum(!take),n_low=sum(!keep),n_fit=nrow(res),n_up=sum(res$FDR<0.05 & res$logFC>0),
              n_down=sum(res$FDR<0.05 & res$logFC<0),diff_calls=sum((res$FDR<0.05)!=(target$FDR<0.05)),
              max_diff_lfc=max(abs(res$logFC-target$logFC)),max_diff_fdr=max(abs(res$FDR-target$FDR)),
              rho_lfc=cor(res$logFC,target$logFC),rho_fdr=cor(res$FDR,target$FDR))
        print(metrics)
        print(y$samples)
        outcomes[[length(outcomes)+1L]] <- metrics
        # For independent Cooler vs Juicer verification and contact controls.
        checks <- cbind(b,as.data.table(y$counts))
        checks[,central_ctrl_M1:=x$arr[3,3,,1][take][keep]]
        fwrite(checks,file.path(Sys.getenv('CACHE_CONTACTS'),sprintf("loops_%s_%dkb.tsv.gz",age,k)),sep="\t")
    }
}
final <- rbindlist(outcomes)
filename <- if(Sys.getenv("USE_DIFFHIC")=="1") "loop_reproduction_source.tsv" else "loop_reproduction.tsv"
fwrite(final,file.path(out,filename),sep="\t")
print(final)
