# reviews/final/coordinates/refit.R
# Address the effect of interval boundaries on the measured DMR population.
# Keep gene and peak families separate, using the same paired count design.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,args[1]%in%c("P12","adult"),args[2]%in%c("genes","peaks"))
stage <- args[1]
unit <- args[2]
home <- Sys.getenv("RESEARCH")
src <- file.path(home,"investigations")
here <- file.path(home,"reviews/final/coordinates")
label <- paste(stage,unit,sep="_")
read_tsv <- function(path) read.delim(path,quote="",comment.char="",check.names=FALSE)
early <- stage=="P12"
files <- if(early) file.path(src,"assay_model/results") else file.path(src,"counts/results")
prior <- read_tsv(file.path(files,if(early)paste0(label,"_counts.tsv.gz") else paste0(label,"_records.tsv.gz")))
old <- read_tsv(file.path(files,if(early)paste0(label,"_exact_models.tsv.gz") else paste0(unit,"_sex_batch_models.tsv.gz")))
old <- old[old$method=="edgeR",]
md <- read_tsv(file.path(files,paste0(stage,"_samples.tsv")))
x <- read_tsv(file.path(here,paste0(label,".tsv.gz")))
as_flag <- function(k) {
    a <- as.logical(k)
    stopifnot(!anyNA(a))
    a
}
archived <- as_flag(x$archived)
current <- as_flag(x$eligible)
stopifnot(sum(archived)==nrow(prior),all(x$source_idx[archived]==prior$source_idx),
          all(x$start[archived]==prior$start), all(x$end[archived]==prior$end),all(current[archived]),
          all(x$Annotation[archived]==prior$Annotation))
md$ko <- as.numeric(md$condition=="mutant")
md$male <- as.numeric(md$sex=="male")
covar <- if(early) model.matrix(~male+ko,md) else model.matrix(~male+factor(batch)+ko,md)
design <- modelMatrixMeth(covar)
stopifnot(nrow(md)==8L,all(md$ko==rep(0:1,each=4)),all(design[,ncol(design)]==as.vector(rbind(md$ko,0))))
print(md)
print(design)
mark_fields <- function(d,m) as.matrix(d[paste0(md$sample_id,"_",m)])
reestimate <- function(d,m) {
    yes <- mark_fields(d,m)
    total <- mark_fields(d,"total_c")
    stopifnot(all(total>0),all(total>=yes),all(yes>=0))
    rate <- 100*yes/total
    effect <- rowMeans(rate[,md$ko==1])-rowMeans(rate[,md$ko==0])
    keep <- rowSums(yes)>0 & rowSums(yes)<rowSums(total)
    mat <- matrix(0,sum(keep),16)
    mat[,c(TRUE,FALSE)] <- yes[keep,]
    mat[,c(FALSE,TRUE)] <- (total-yes)[keep,]
    fit <- glmQLFit(mat,design=design,lib.size=rep(1e6,16),robust=TRUE,legacy=FALSE)
    r <- glmQLFTest(fit,coef=ncol(design))$table
    result <- data.frame(effect=effect,beta=NA_real_,p=1)
    result$p[keep] <- r$PValue
    result$beta[keep] <- r$logFC
    result$q <- p.adjust(result$p,"BH")
    result$call <- ifelse(result$q<.05,sign(result$beta),0)
    stopifnot(!anyNA(result$call),all(is.finite(result$q)),all(is.finite(result$effect)))
    cat(m,"n", nrow(d),"estimable",sum(keep),"dispersion",fit$dispersion[1],"\n")
    result
}
records <- list()
effects <- list()
or_table <- list()
diffs <- list()
summary <- function(name,mark,e,d) {
    cut <- if(unit=="peaks") c("K119ub_Up","K119ub_Down","K119ub_Invariant") else "Gene"
    ok <- if(name=="archive") as_flag(d$analysis) else as_flag(d$eligible_mask)
    for(k in cut) {
        i <- which(d$Annotation==k)
        s <- e[i,]
        records[[length(records)+1L]] <<- data.frame(stage=stage,unit=unit,family=name,mark=mark,
            group=k,n=length(i),mean_pp=mean(s$effect),median_pp=median(s$effect),
            positive=sum(s$effect>1e-7),negative=sum(s$effect< -1e-7),up=sum(s$call==1),
            down=sum(s$call== -1),neither=sum(s$call==0),masked=sum(!ok[i]))
    }
    if(unit=="peaks") {
        for(subset in c("all","clean")) for(a in c(1,-1)) {
            cmp <- if(a==1) "K119ub_Up" else "K119ub_Down"
            group <- (subset=="all" | ok) & d$Annotation%in%c(cmp,"K119ub_Invariant")
            miss <- c("none",paste0("chr",1:19))
            margins <- t(vapply(miss,function(chr) {
                keep <- group & d$chrom!=chr
                A <- keep & d$Annotation==cmp
                B <- keep & d$Annotation=="K119ub_Invariant"
                g <- sum(e$call[A]==a)
                h <- sum(e$call[B]==a)
                c(g,sum(A),h,sum(B))
            },numeric(4)))
            t1 <- margins[1,]
            odds <- with(as.data.frame(margins),V1*(V4-V3)/(V3*(V2-V1)))
            low <- high <- NA_real_
            if(all(odds>0 & is.finite(odds))) {
                half <- qt(.975,18)*18/sqrt(19)*sd(log(odds[-1]))
                low <- odds[1]*exp(-half)
                high <- odds[1]*exp(half)
            }
            or_table[[length(or_table)+1L]] <<- data.frame(stage=stage,family=name,subset=subset,
                mark=mark,group=cmp,agree=t1[1],n=t1[2],ref_agree=t1[3],ref_n=t1[4],OR=odds[1],lo=low,hi=high)
        }
    }
}
for (m in c("mc","hmc","modc")) {
    base <- reestimate(prior,m)
    release <- old[old$mark==m,]
    if(!(early && m=="modc")){
        stopifnot(nrow(release)==nrow(base),all(release$source_idx==prior$source_idx))
        error <- max(abs(release$q-base$q))
        cat("original q check",m,error,"\n")
        stopifnot(error<1e-8)
    }
    summary("archive",m,base,prior)
    fixed <- reestimate(x[archived,],m)
    summary("endpoints",m,fixed,x[archived,])
    full <- if(all(archived==current)) fixed else reestimate(x[current,],m)
    summary("updated",m,full,x[current,])
    k <- x[current,c("row_id","source_idx","chrom","zero_based_start","exclusive_end","Annotation","archived","edge_added")]
    ok <- as_flag(k$archived)
    stopifnot(all(k$source_idx[ok]==prior$source_idx))
    k$mark <- m
    k$original_pp <- k$original_q <- k$original_call <- k$endpoint_q <- k$endpoint_call <- NA_real_
    k$original_pp[ok] <- base$effect
    k$original_q[ok] <- base$q
    k$original_call[ok] <- base$call
    k$endpoint_q[ok] <- fixed$q
    k$endpoint_call[ok] <- fixed$call
    k <- cbind(k,full)
    stopifnot(all(k$effect[ok]==fixed$effect))
    effects[[m]] <- k
    abs_change <- abs(base$effect-fixed$effect)
    direct <- as_flag(k$edge_added[ok])
    stopifnot(max(abs_change[!direct])<1.e-10)
    a <- base$call!=fixed$call
    b <- base$call!=full$call[ok]
    diffs[[m]] <- data.frame(stage=stage,unit=unit,mark=m,n=nrow(base),n_edge=sum(direct),
             median_abs_pp=median(abs_change),mean_abs_pp=mean(abs_change),max_abs_pp=max(abs_change),
             gt_one_pp=sum(abs_change>1),changed_sign=sum(sign(base$effect)*sign(fixed$effect)<0 & abs_change>1e-7),
             changed_calls=sum(a),changed_calls_direct=sum(a&direct),changes_updated=sum(b),changes_updated_direct=sum(b&direct))
}
both <- function(s) {
    m <- effects$mc
    h <- effects$hmc
    t <- effects$modc
    stopifnot(all(m$row_id==h$row_id),all(t$row_id==m$row_id))
    joint <- (m[[s]]==1)&(h[[s]]== -1)
    data.frame(stage,unit,field=s,n=sum(!is.na(joint)),opposing=sum(joint,na.rm=TRUE),
        total_gain=sum(joint & t[[s]]==1,na.rm=TRUE),total_loss=sum(joint & t[[s]]== -1,na.rm=TRUE))
}
save <- function(t,suffix) {
    out <- file.path(here,paste0(label,"_",suffix,".tsv"))
    if(suffix=="effects") {
        out <- gzfile(paste0(out,".gz"),"wt")
        on.exit(close(out))
    } else print(t)
    write.table(t,out,quote=FALSE,row.names=FALSE,sep="\t",na="NA")
}
save(do.call(rbind,diffs),"changes")
save(do.call(rbind,records),"calls")
save(do.call(rbind,lapply(c("original_call","endpoint_call","call"),both)),"opposing")
if(unit=="peaks") save(do.call(rbind,or_table),"enrichment")
save(do.call(rbind,effects),"effects")
print(sessionInfo())
