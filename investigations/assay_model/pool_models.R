#!/usr/bin/env Rscript
# investigations/assay_model/pool_models.R
# Compare equal-pool and paired count models on the same genomic regions.
suppressPackageStartupMessages({library(limma);library(edgeR)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
stage <- match.arg(args[1], c("P12","adult"))
kind <- match.arg(args[2], c("genes","peaks"))
input <- match.arg(args[3], c("exact","rounded"))
root <- file.path(Sys.getenv("RESEARCH"),"investigations")
destination <- file.path(root,"assay_model/results")
prefix <- paste(stage,kind,sep="_")
read_tab <- function(path) {
    read.delim(path,header=TRUE,check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="")
}
save_tab <- function(x,suffix) {
    path <- file.path(destination,paste(prefix,input,suffix,sep="_"))
    handle <- if (endsWith(path,".gz")) gzfile(path,"wt") else file(path,"wt")
    on.exit(close(handle))
    write.table(x,handle,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
if (input=="exact") {
    d <- read_tab(file.path(destination,paste0(prefix,"_counts.tsv.gz")))
    m <- read_tab(file.path(destination,paste0(stage,"_samples.tsv")))
    coverage <- as.matrix(d[paste0(m$sample_id,"_total_c")])
    stopifnot(all(coverage>0))
} else {
    original <- read_tab(file.path(root,"spatial/legacy",paste0(prefix,".tsv.gz")))
    original$source_idx <- seq_len(nrow(original))-1L
    d <- original[as.logical(original$autosome),]
    info <- read_tab(file.path(Sys.getenv("RESEARCH"),"manifests/evoc_samples.tsv"))
    m <- info[info$stage==stage,c("sample_id","stage","condition","sex","batch")]
    m <- m[order(m$sample_id),]
}
stopifnot(nrow(m)==8L,all(m$condition==rep(c("control","mutant"),each=4)),!anyDuplicated(d$source_idx))
m$gt <- as.numeric(m$condition=="mutant")
m$male <- as.numeric(m$sex=="male")
x <- if (stage=="adult") model.matrix(~male+factor(batch)+gt,m) else model.matrix(~male+gt,m)
stopifnot(nrow(x)==8L,qr(x)$rank==ncol(x),identical(colnames(x)[ncol(x)],"gt"))
print(m)
print(x)
designs <- list(genotype=x)
# Artificial contrasts orthogonal to genotype and recorded main effects.
# At P12 balance within every genotype x sex stratum. Adult strata lack that replication.
for (i in 0:127) {
    z <- c(0L,rev(as.integer(intToBits(i)[1:7])))
    if (any(crossprod(z-.5,x)!=0)) next
    if (stage=="P12" && any(colSums(matrix(z,nrow=2))!=1)) next
    designs[[paste0("pseudo_",paste(z,collapse=""))]] <- cbind(x,diagnostic=z)
}
stopifnot(length(designs)>1L)
all_outputs <- list()
summaries <- list()

# The library count in a design remains 8. In limma, use unweighted pool observations,
# and let the residual variance trend with the number of retained cytosines.
run_limma <- function(p,design,method) {
    out <- data.frame(estimate=rep(NA_real_,nrow(d)),se=NA_real_,p=rep(1,nrow(d)),df=NA_real_)
    ok <- rowSums(abs(p-rowMeans(p)))>1.e-12
    transform <- if (method=="unweighted") p*100 else asin(sqrt(p))
    model <- lmFit(transform[ok,,drop=FALSE],design)
    variable <- is.finite(model$sigma)&model$sigma>1e-10
    if (!all(variable)) {
        cat("No residual variation in",sum(!variable),"additional rows\n")
        ok[which(ok)[!variable]] <- FALSE
        model <- lmFit(transform[ok,,drop=FALSE],design)
    }
    model <- eBayes(model,trend=log10(d$num_contexts[ok]),robust=TRUE)
    j <- ncol(design)
    out$estimate[ok] <- model$coefficients[,j]
    out$se[ok] <- sqrt(model$s2.post)*model$stdev.unscaled[,j]
    out$p[ok] <- model$p.value[,j]
    out$df[ok] <- model$df.total
    if(method=="unweighted") {
        stopifnot(max(abs(out$estimate[ok]-100*(rowMeans(p[ok,design[,j]==1])-rowMeans(p[ok,design[,j]==0]))))<1e-6)
    }
    out
}

# Interleaved success / other counts within each pool. With sample-specific
# intercepts, matched offsets within a pair cancel from the target coefficient.
run_edge <- function(count,design) {
    other <- coverage-count
    stopifnot(all(count>=0),all(other>=0))
    ok <- rowSums(count)>0 & rowSums(other)>0
    obs <- matrix(NA_real_,nrow=sum(ok),ncol=16)
    obs[,seq(1,16,2)] <- count[ok,,drop=FALSE]
    obs[,seq(2,16,2)] <- other[ok,,drop=FALSE]
    model <- modelMatrixMeth(design)
    j <- ncol(model)
    stopifnot(all(model[seq(1,16,2),j]==design[,ncol(design)]),
              all(model[seq(2,16,2),j]==0),qr(model)$rank==j)
    fit <- glmQLFit(obs,design=model,lib.size=rep(1e6,16),robust=TRUE,legacy=FALSE)
    test <- glmQLFTest(fit,coef=j)
    out <- data.frame(estimate=rep(NA_real_,nrow(d)),se=NA_real_,p=rep(1,nrow(d)),df=NA_real_)
    out$p[ok] <- test$table$PValue
    out$estimate[ok] <- test$table$logFC
    out$df[ok] <- test$df.total
    cat("edgeR",sum(ok),"estimable tests, common dispersion",head(fit$dispersion,1),"\n")
    out
}

for (mark in c("mc","hmc")) {
    y <- as.matrix(d[paste0(m$sample_id,"_",mark)])
    p <- if(input=="exact") y/coverage else y
    stopifnot(all(is.finite(p)),min(p)>=0,max(p)<=1)
    delta <- rowMeans(p[,m$gt==1])-rowMeans(p[,m$gt==0])
    tolerance <- if(input=="exact") 1.e-8 else .00101
    stopifnot(max(abs(delta-d[[paste0(mark,"_delta")]]))<tolerance)
    methods <- c("arcsine","unweighted")
    if (input=="exact") methods <- c(methods,"edgeR")
    regions <- list(all=rep(TRUE,nrow(d)),lt50=d$num_contexts<50,ge1000=d$num_contexts>=1000,
                  filtered=as.logical(d$analysis))
    if (kind=="peaks") for (g in unique(d$Annotation)) regions[[g]] <- d$Annotation==g
    release <- d[[paste0(mark,"_q")]]<.05
    for (name in names(designs)) {
        design <- designs[[name]]
        for (method in methods) {
            # Run the computationally larger count method in the target comparison
            # and the first and last design-matched stress tests.
            if(method=="edgeR" && !name %in% names(designs)[c(1,2,length(designs))]) next
            out <- if(method=="edgeR") run_edge(y,design) else run_limma(p,design,method)
            stopifnot(all(is.finite(out$p)),all(out$p>=0),max(out$p)<=1)
            out$q <- p.adjust(out$p,"BH")
            called <- out$q<.05
            if (name=="genotype") {
                key <- paste(mark,method,sep="_")
                all_outputs[[key]] <- data.frame(source_idx=d$source_idx,mark=mark,method=method,
                             estimate=out$estimate,se=out$se,df=out$df,p=out$p,q=out$q,delta=delta,
                             released_q=d[[paste0(mark,"_q")]])
            }
            cat(mark,name,method,"called",sum(called),"\n")
            for (g in names(regions)) {
                sel <- regions[[g]]
                summaries[[length(summaries)+1L]] <- data.frame(stage=stage,inputs=input,kind=kind,region=g,mark=mark,
                   design=name,method=method,n=sum(sel),estimable=sum(is.finite(out$estimate[sel])),
                   p05=sum(out$p[sel]<.05),q05=sum(called[sel]),pos=sum((out$estimate>0 & called)[sel]),
                   neg=sum((out$estimate<0 & called)[sel]),released=sum(release[sel]),also_released=sum((release&called)[sel]))
            }
        }
    }
}
save_tab(do.call(rbind,all_outputs),"models.tsv.gz")
save_tab(do.call(rbind,summaries),"summary.tsv")
sessionInfo()
