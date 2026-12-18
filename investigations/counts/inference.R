#!/usr/bin/env Rscript
# investigations/counts/inference.R
# Estimate adult effects on amount, separate forms, and relative composition from exact regional counts.
suppressPackageStartupMessages({library(edgeR);library(limma)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
unit <- match.arg(args[1],c("genes","peaks"))
adjust <- match.arg(args[2],c("sex","sex_batch"))
root <- file.path(Sys.getenv("RESEARCH"),"investigations","counts","results")
read_data <- function(name) {
    read.delim(file.path(root,name),check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="")
}
d <- read_data(paste0("adult_",unit,"_records.tsv.gz"))
md <- read_data("adult_samples.tsv")
md$gt <- as.integer(md$condition=="mutant")
md$male <- as.integer(md$sex=="male")
stopifnot(nrow(md)==8,nrow(d)>0,all(d$unit==unit),!anyDuplicated(d$source_idx))
x <- if(adjust=="sex_batch") model.matrix(~male+factor(batch)+gt,md) else model.matrix(~male+gt,md)
stopifnot(qr(x)$rank==ncol(x),colnames(x)[ncol(x)]=="gt")
print(md)
print(x)
counts <- function(field) as.matrix(d[paste0(md$sample_id,"_",field)])
n <- counts("total_c")
m <- counts("mc")
h <- counts("hmc")
s <- counts("modc")
tmod <- m+h
stopifnot(all(n>0),all(s>=tmod),all(n>=s))
cases <- list(mc=m,hmc=h,modc=s,typed=tmod,share=h,untyped=s-tmod)
# The fraction of all C calls that are untyped is a library and context diagnostic.
# Its changes are descriptive and should not be assigned a biological meaning.

limma_fit <- function(frac,design,sites,transform) {
    # Constant rows and nonestimable variances stay in the test family with p=1.
    v <- if(transform=="asin") asin(sqrt(frac)) else frac*100
    out <- data.frame(beta=rep(NA_real_,nrow(v)),se=NA_real_,df=NA_real_,p=1)
    good <- rowSums(abs(v-rowMeans(v)))>1.e-12
    model <- lmFit(v[good,,drop=FALSE],design)
    active <- is.finite(model$sigma)&model$sigma>1.e-10
    if(any(!active)){
        good[which(good)[!active]] <- FALSE
        model <- lmFit(v[good,,drop=FALSE],design)
    }
    model <- eBayes(model,trend=log10(sites[good]),robust=TRUE)
    j <- ncol(design)
    out$beta[good] <- model$coefficients[,j]
    out$se[good] <- model$stdev.unscaled[,j]*sqrt(model$s2.post)
    out$df[good] <- model$df.total
    out$p[good] <- model$p.value[,j]
    stopifnot(all(is.finite(out$se[good])),all(out$se[good]>0))
    out
}

edge_fit <- function(a,den,design) {
    model <- modelMatrixMeth(design)
    stopifnot(qr(model)$rank==ncol(model),all(model[seq(1,16,2),ncol(model)]==md$gt),
              all(model[seq(2,16,2),ncol(model)]==0))
    out <- data.frame(beta=rep(NA_real_,nrow(a)),se=NA_real_,df=NA_real_,p=1)
    keep <- rowSums(a)>0 & rowSums(den-a)>0
    k <- matrix(NA_real_,sum(keep),16)
    k[,seq(1,16,2)] <- a[keep,,drop=FALSE]
    k[,seq(2,16,2)] <- (den-a)[keep,,drop=FALSE]
    stopifnot(all(k>=0))
    fit <- glmQLFit(k,design=model,lib.size=rep(1e6,16),robust=TRUE,legacy=FALSE)
    test <- glmQLFTest(fit,coef=ncol(model))
    out$beta[keep] <- test$table$logFC
    out$p[keep] <- test$table$PValue
    out$df[keep] <- test$df.total
    cat("edgeR common dispersion",head(fit$dispersion,1),"sites with counts",sum(keep),"\n")
    out
}

model_rows <- list()
for (nm in names(cases)){
    denom <- if(nm=="share") tmod else n
    use <- if(nm=="share") rowSums(tmod<10|tmod/n<.20)==0 else rep(TRUE,nrow(d))
    obs <- cases[[nm]][use,,drop=FALSE]
    den <- denom[use,,drop=FALSE]
    p <- obs/den
    stopifnot(all(is.finite(p)),min(p)>=0,max(p)<=1)
    c0 <- rowMeans(p[,md$gt==0,drop=FALSE])
    c1 <- rowMeans(p[,md$gt==1,drop=FALSE])
    if(nm %in% c("mc","hmc")){
        stopifnot(max(abs(c1-c0-d[[paste0("new_",nm,"_delta")]][use]))<1.e-8)
    }
    for (method in c("percent","asin","edgeR")){
        if(method=="edgeR" && nm %in% c("typed","untyped"))next
        r <- if(method=="edgeR") edge_fit(obs,den,x) else limma_fit(p,x,d$new_sites[use],method)
        ok <- which(is.finite(r$beta))
        if(method=="percent")stopifnot(max(abs(r$beta[ok]-100*(c1-c0)[ok]))<1.e-7)
        stopifnot(all(is.finite(r$p)),all(r$p>=0),max(r$p)<=1)
        q <- p.adjust(r$p,"BH")
        model_rows[[length(model_rows)+1L]] <- cbind(data.frame(source_idx=d$source_idx[use],
                mark=nm,method=method,control=100*c0,mutant=100*c1,delta=100*(c1-c0),q=q),r)
        cat(unit,adjust,nm,method,"eligible",sum(use),"estimable",length(ok),"up",sum(q[ok]<.05&r$beta[ok]>0),
            "down",sum(q[ok]<.05&r$beta[ok]<0),"\n")
    }
}
full <- do.call(rbind,model_rows)
path <- file.path(root,paste0(unit,"_",adjust,"_models.tsv.gz"))
tmp <- paste0(path,".partial")
f <- gzfile(tmp,"wt")
write.table(full,f,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
close(f)
stopifnot(file.rename(tmp,path))
print(sessionInfo())
