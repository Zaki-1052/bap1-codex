# investigations/polycomb/code/propensity_verify.R
# Check out-of-chromosome models by explicit standardization, ridge normal
# equations and the rank-sum identity for AUC. Counts determine each target.
options(warn=1)
root <- file.path(Sys.getenv("PC"),"results")
readtab <- function(path) read.delim(file.path(root,path),check.names=FALSE,stringsAsFactors=FALSE)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,args %in% c("normal","ub"))
study <- function(path) readtab(paste0("propensity_",args,"_",path))
error <- function(x,y,tol=1e-8) {
  stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),all(is.finite(y)))
  e <- max(abs(x-y))
  if(e>tol) stop(sprintf("Maximum absolute difference %.12g across %d entries",e,length(x)))
  e
}
features <- study("features.tsv")
d <- study("inputs.tsv.gz")
p <- study("prediction.tsv.gz")
metrics <- study("quality.tsv")
stopifnot(!anyDuplicated(d$landmark),nrow(d)==4752L,length(unique(d$chrom))==19L)
controls <- as.logical(d$new_site)
stopifnot(sum(controls)==54L)
s <- readtab("raw_adult_samples.tsv")
obs <- readtab("raw_adult_active_map30.tsv.gz")
counts <- obs[match(d$landmark,obs$landmark),]
stopifnot(identical(d$landmark,counts$landmark),all(counts$center==d$center))
s <- s[order(s$condition,s$rep),]
stopifnot(all(s$rep==rep(1:4,2)),all(s$condition==rep(c("ctrl","mut"),each=4)))
obs <- log2(sweep(as.matrix(counts[,s$key]),2,s$map30,"/")*1e6+.25)
target <- function(group) {
  ix <- switch(group,all=1:4,A=1:2,B=3:4)
  x <- rowMeans(obs[,ix+4])
  cbind(mutant=x,difference=x-rowMeans(obs[,ix]))
}
# Numeric and binary control features. R reads some pandas Boolean columns as strings.
variables <- unique(features$feature)
design <- sapply(d[,variables],function(x) {
  if(is.character(x)) {
    stopifnot(all(x%in%c("True","False")))
    x <- as.logical(x)
  }
  as.numeric(x)
})
stopifnot(all(is.finite(design)),identical(colnames(design),variables))
ranks <- unique(features$feature[as.logical(features$rank_training)])
stopifnot(length(ranks)==10L)
standardize <- function(data,keep) {
  for(key in ranks) {
    x <- data[,key]
    v <- x[keep]
    # Training-set empirical midrank evaluated at both training and test values.
    lower <- length(v)-findInterval(-x,sort(-v))
    upper <- findInterval(x,sort(v))
    u <- .5*(lower+upper)/length(v)
    stopifnot(max(abs(u[keep]-(rank(v)-.5)/length(v)))<1e-12)
    data[,key] <- u
  }
  data <- sweep(data,2,colMeans(data[keep,]),"-")
  sd <- sqrt(colMeans(data[keep,]^2))
  sd[sd==0] <- 1
  sweep(data,2,sd,"/")
}
series <- list()
# Refit all models for the pooled outcome and both disjoint half-panel predictions.
for(training0 in c("all","A","B")) {
  held <- switch(training0,all="all",A="B",B="A")
  y <- target(training0)
  test <- target(held)
  pp <- subset(p,training==training0 & testing==held)
  mm <- subset(metrics,training==training0 & testing==held)
  fits <- array(NA_real_,c(nrow(d),2L,length(unique(features$model))),
      dimnames=list(NULL,colnames(test),unique(features$model)))
  mu <- matrix(NA_real_,nrow(d),ncol(test))
  for(chr in unique(d$chrom)) {
    keep <- d$chrom!=chr
    train <- standardize(design,keep)
    avg <- colMeans(y[keep,])
    rhs <- sweep(y[keep,],2,avg,"-")
    mu[!keep,] <- matrix(avg,byrow=TRUE,nrow=sum(!keep),ncol=2L)
    for(model0 in unique(features$model)) {
      use <- features$feature[features$model==model0]
      x <- train[keep,use,drop=FALSE]
      b <- solve(crossprod(x)+diag(.03*sum(keep),ncol(x)),crossprod(x,rhs))
      fits[!keep,,model0] <- sweep(train[!keep,use,drop=FALSE]%*%b,2,avg,"+")
    }
  }
  stopifnot(all(is.finite(fits)),all(is.finite(mu)))
  for(j in 1:2) {
    outcome <- colnames(test)[j]
    q <- subset(pp,target==outcome)
    stopifnot(identical(q$landmark,d$landmark))
    error(mu[,j],q$baseline)
    error(test[,j],q$observed)
    for(model0 in unique(features$model)) {
      reported <- subset(mm,model==model0&target==outcome)
      stopifnot(nrow(reported)==1L)
      score <- fits[,j,model0]
      frac <- 1-sum((score-test[,j])^2)/sum((mu[,j]-test[,j])^2)
      n <- sum(controls)
      auc <- (sum(rank(score)[controls])-n*(n+1)/2)/n/sum(!controls)
      # For near-tied one-feature predictions, compare on the recorded order
      # after confirming every fitted value agrees across implementations.
      recorded <- q[[model0]]
      precision <- error(score,recorded)
      auc0 <- (sum(rank(recorded)[controls])-n*(n+1)/2)/n/sum(!controls)
      error(auc0,reported$peak_auc)
      cutoff <- sort(recorded,decreasing=TRUE)[713L]
      above <- recorded>cutoff
      tied <- recorded==cutoff
      left <- 713L-sum(above)
      lo <- sum(above&controls)+max(0,left-sum(tied&!controls))
      hi <- sum(above&controls)+min(left,sum(tied&controls))
      stopifnot(lo==reported$min_top15,hi==reported$max_top15,
                lo<=reported$top15,hi>=reported$top15)
      series[[length(series)+1L]] <- data.frame(training=training0,testing=held,
            outcome,model=model0,Q2=frac,Q2_error=error(frac,reported$Q2),max_point_error=precision,
            auc_refit=auc,auc_recorded=auc0,possible_min=lo,possible_max=hi)
    }
  }
  cat("Fitted all models from",training0,"to",held,"\n")
}
out <- do.call(rbind,series)
stopifnot(nrow(out)==nrow(metrics))
cat("Verified",nrow(out),"model summaries and",nrow(d)*nrow(out),"predictions\n",
    "Maximum errors",max(out$max_point_error),max(out$Q2_error),"\n",
    "AUC difference after numerical ties",max(abs(out$auc_refit-out$auc_recorded)),"\n")
write.table(out,file.path(root,paste0("propensity_verify_",args,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
print(sessionInfo())
