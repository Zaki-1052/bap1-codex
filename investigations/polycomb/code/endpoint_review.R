# investigations/polycomb/code/endpoint_review.R
# Check the 9,132-window denominator and fixed benchmark with separate fits.
# Use the same edgeR implementation, a different parameterization for change,
# direct matrices for calibration and explicit condition indicators.
options(warn=1)
suppressPackageStartupMessages(library(edgeR))
root <- file.path(Sys.getenv("PC"),"results")
readtab <- function(file) read.delim(file.path(root,file),check.names=FALSE,stringsAsFactors=FALSE)
check <- function(x,y,tol=1e-6) {
  stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),all(is.finite(y)))
  e <- max(abs(x-y))
  if(e>tol)stop(sprintf("Maximum discrepancy %.12g",e))
  e
}
s <- readtab("raw_adult_samples.tsv")
meta <- readtab("coding_adult_libraries.tsv")
primary <- readtab("joint_sites_all.tsv.gz")
sites <- readtab("endpoint_mask_sites.tsv.gz")
group <- readtab("endpoint_mask_groups.tsv")
tab <- readtab("endpoint_mask_counts.tsv.gz")
controls <- readtab("raw_adult_reference_map30.tsv.gz")
raw <- readtab("raw_adult_active_map30.tsv.gz")
stopifnot(nrow(s)==8L,nrow(raw)==9132L,nrow(sites)==4752L,nrow(primary)==4752L,
          setequal(sites$landmark,primary$landmark),!anyDuplicated(raw$landmark),!anyDuplicated(tab$landmark))
columns <- meta$key
samples <- s[match(columns,s$key),]
stopifnot(identical(samples$key,columns),identical(samples$collection_date,meta$collection),
          identical(samples$condition,meta$condition),all(samples$map30==meta$map30))
n <- nrow(raw)
mat <- as.matrix(raw[,columns])
rownames(mat) <- raw$landmark
ok <- rowSums(mat)>=15
y <- mat[ok,]
mut <- samples$condition=="mut"
stopifnot(identical(mut,rep(c(FALSE,TRUE),each=4)))
calibrate <- function(m) {
  m <- as.matrix(m)
  typical <- apply(m,2,median)
  signal <- t(t(m)/typical)
  benchmark <- quantile(rowMeans(signal[,!mut]),probs=.1,names=FALSE)
  typical*benchmark
}
expected <- calibrate(controls[!as.logical(controls$held),columns])
# Reference calibration is fixed inside every model and interval here.
set.seed(343719L)
refit <- function(test) {
  if(test=="difference"){
    collection <- factor(samples$collection_date)
    design <- model.matrix(~0+collection+mut)
    stopifnot(ncol(design)==4L)
    depth <- samples$map30
  } else {
    design <- cbind(1*(!mut),1*mut)
    depth <- expected
  }
  colnames(design) <- paste0("term",seq_len(ncol(design)))
  fit <- glmQLFit(y,design=design,lib.size=depth,robust=TRUE,legacy=FALSE)
  out <- glmQLFTest(fit,coef=ncol(design))
  p <- out$table$PValue
  fdr <- p.adjust(p,n=n,method="BH")
  if(test=="difference") {
    ref <- subset(readtab("raw_adult_change.tsv.gz"),population=="active" & mode=="map30" &
                    scale=="depth" & model=="date" & filter=="pooled")
    p_error <- check(p,ref$PValue)
    signed <- out$table$logFC
    tested_error <- check(signed,ref$logFC)
  } else {
    ref <- subset(readtab("raw_adult_level.tsv.gz"),mode=="map30" & reference=="primary" & quantile==.1)
    p_error <- check(p,ref$p)
    # No pseudocount in this comparison. A fitted all-zero endpoint can
    # have a nonfinite log coefficient but its fitted count is still zero.
    signed <- fit$fitted.values[,5]/depth[5]-1
    tested_error <- check(signed,ref$level/ref$cutoff-1)
  }
  stopifnot(identical(ref$landmark,rownames(y)))
  fdr_error <- check(fdr,ref$FDR)
  f <- data.frame(landmark=rownames(y),yes=fdr<.05 & signed>0,no=fdr<.05 & signed<0)
  a <- f[match(sites$landmark,f$landmark),]
  high <- !is.na(a$yes)&a$yes
  low <- !is.na(a$no)&a$no
  x <- if(test=="difference")c("gain","loss") else c("above","below")
  stopifnot(all(high==as.logical(sites[[x[1]]])),all(low==as.logical(sites[[x[2]]])))
  cat(test,"max discrepancies",p_error,fdr_error,tested_error,"\n")
  list(high=high,low=low,untested=is.na(a$yes),quality=data.frame(test,n=n,fitted=sum(ok),
      tested_here=sum(!is.na(a$yes)),high=sum(high),low=sum(low),missing=sum(is.na(a$yes)),
      p_error,fdr_error,tested_error))
}
change <- refit("difference")
level <- refit("endpoint")
stopifnot(sum(change$high)==1897L,sum(change$low)==13L,sum(change$high & level$low)==1685L,
          sum(level$low)==4444L,sum(level$high)==81L,sum(level$untested)==82L)
gener <- as.logical(sites$gene_panel)
three <- as.logical(sites$three_mark)
groups <- list(all=rep(TRUE,nrow(sites)),low_gains=change$high&level$low,three_mark=three,
               other_genes=gener&!three,new_peaks=as.logical(sites$new_site))
rows <- list()
for(code in names(groups)) {
  x <- groups[[code]]
  rows[[code]] <- data.frame(group=code,n=sum(x),increase=sum(change$high[x]),decrease=sum(change$low[x]),
        no_direction=sum(!change$high[x]&!change$low[x]&!change$untested[x]),untested=sum(change$untested[x]),
        below=sum(level$low[x]),above=sum(level$high[x]),
        uncertain=sum((!level$low & !level$high & !level$untested)[x]))
}
audit <- do.call(rbind,rows)
print(audit)
targets <- match(sites$landmark,tab$landmark)
ranked <- match(controls$landmark[!as.logical(controls$held)],tab$landmark)
stopifnot(!anyNA(c(targets,ranked)),length(ranked)==11393L,length(intersect(targets,ranked))==0L)
errors <- c()
for(mode in c("original","hard","full")){
  v <- as.matrix(tab[,paste0(mode,"_",columns)])
  denominator <- calibrate(v[ranked,])
  if(mode=="original"){
    check(denominator,expected)
    check(v[targets,],mat[match(sites$landmark,rownames(mat)),])
  }
  ratio <- t(t(v[targets,mut])/denominator[mut])
  errors <- c(errors,check(rowMeans(ratio),sites[[paste0(mode,"_mut")]]))
  for(code in names(groups)){
    x <- groups[[code]]
    z <- ratio[x,]
    rec <- group[group$profile==mode & group$reference=="primary" & group$group==code & group$condition=="mut",]
    stopifnot(nrow(rec)==1L,rec$n==sum(x),rec$below==sum(rowMeans(z)<1),
              rec$below_in_all_four==sum(apply(z,1,max)<1))
    fit <- t.test(colMeans(z))
    errors <- c(errors,check(c(fit$estimate,fit$conf.int),c(rec$mean,rec$low,rec$high)))
  }
}
cat("Maximum error in relative abundance and group intervals",max(errors),"\n")
write.table(audit,file.path(root,"endpoint_review_groups.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(rbind(change$quality,level$quality),file.path(root,"endpoint_review_models.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
print(sessionInfo())

