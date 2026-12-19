# investigations/polycomb/code/me1_verify.R
# Independent checks of the 25 kb selections, held-out predictions and threshold counts.
options(warn=1)
root <- file.path(Sys.getenv("PC"), "results")
readtab <- function(x) read.delim(file.path(root,x),check.names=FALSE)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L, args[1] %in% c("initial","all"))
phase <- args[1]
loadresult <- function(a,b) readtab(sprintf("%s_%s_%s",a,phase,b))
close_enough <- function(x,y,eps=1e-7) {
  stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),max(abs(x-y))<eps)
  max(abs(x-y))
}
genes <- loadresult("me1_gene","features.tsv.gz")
blocks <- loadresult("me1_within","data.tsv.gz")
scores <- loadresult("me1_prediction","summary.tsv")
est <- loadresult("me1_prediction","coefficients.tsv")
weights <- loadresult("me1_within","weights.tsv.gz")
within <- loadresult("me1_within","effects.tsv")
observations <- loadresult("me1_prediction","predictions.tsv.gz")
selected <- genes[genes$gene_bp>=100000 & as.logical(genes$expressed),]
stopifnot(nrow(selected)==1471L, !anyDuplicated(selected$id),all(is.finite(selected$adult_fit)))
first <- as.logical(blocks$expressed)&as.logical(blocks$internal)
interior <- blocks[first,]
interior$ln_clean <- log(interior$bp)
interior <- interior[ave(interior$block,interior$id,FUN=length)>=2,]
stopifnot(length(unique(interior$id))==1451L,nrow(interior)==11509L)
print(sessionInfo())
cat("Checking long-gene tails\n")
cutoff <- quantile(selected$me1_fit,c(.25,.75))
low <- selected$me1_fit<=cutoff[1]
high <- selected$me1_fit>=cutoff[2]
stopifnot(sum(high)==368L,sum(low)==368L)
hist <- subset(readtab("coding_methyl_rates.tsv"),predictor=="me1" & subset=="long_expressed")
outcomes <- list(gain=selected$adult_fit>0 & selected$q_adult<.05,
                 loss=selected$adult_fit<0 & selected$q_adult<.05,
                 above_half=selected$adult_fit>.5,below_half=selected$adult_fit<(-.5),
                 positive=selected$adult_fit>0,negative=selected$adult_fit<0)
for(k in names(outcomes)){
  a <- hist[hist$endpoint==k,]
  test <- outcomes[[k]]
  close_enough(c(a$events_case,a$events_other),c(sum(test&low),sum(test&high)))
  cat(k,sum(test&low),sum(test&high),"each out of",sum(low),"\n")
}
out <- list()
for(area in c("long","within_inner")) {
  data <- if(area=="long") selected else interior
  chromosome <- data$chrom
  size <- ave(seq_len(nrow(data)),data$id,FUN=length)
  wk <- 1/size
  nameset <- c("me1","k36","both","core","core_me1","core_k36","complete")
  if(phase=="all") nameset <- c(nameset,"reference_complete")
  for(kind in c("pooled",if(area=="long") "fit" else NULL)){
    mask <- scores$scope==area & scores$version==kind & scores$outcome=="adult"
    sc <- scores[mask,]
    target <- unique(sc$endpoint)
    stopifnot(length(target)==1L)
    pred <- subset(observations,scope==area & version==kind & outcome=="adult")
    stopifnot(identical(data$id,pred$id))
    if(area=="within_inner") stopifnot(all(data$block==pred$block))
    for(label in nameset) {
      co <- subset(est,scope==area & version==kind & outcome=="adult" & model==label)
      tab <- data[,c(target,co$feature)]
      if(area=="within_inner") tab[] <- lapply(tab,function(x) as.numeric(x)-ave(as.numeric(x),data$id))
      stopifnot(all(vapply(tab,is.numeric,logical(1))))
      model <- reformulate(co$feature,response=target)
      train <- lm(model,data=tab,weights=wk)
      predicted <- null <- rep(NA_real_,nrow(data))
      for(chr in unique(chromosome)) {
        fit <- lm(model,data=tab,weights=wk,subset=chromosome!=chr)
        j <- chromosome==chr
        predicted[j] <- predict(fit,newdata=tab[j,,drop=FALSE])
        null[j] <- weighted.mean(tab[[target]][!j],wk[!j])
      }
      score <- 1-sum(wk*(predicted-tab[[target]])^2)/sum(wk*(null-tab[[target]])^2)
      record <- data.frame(scope=area,version=kind,model=label,n=nrow(data),Q2=score,
                   score_error=close_enough(score,sc$Q2[sc$model==label]),
                   point_error=close_enough(predicted,pred[[label]]),
                   coefficient_error=close_enough(co$coefficient,unname(coef(train)[-1])))
      out[[length(out)+1]] <- record
      print(record)
    }
  }
}
out <- do.call(rbind,out)
write.table(out,file=file.path(root,sprintf("me1_validation_%s_scores.tsv",phase)),sep="\t",quote=FALSE,row.names=FALSE)
# Use each human-readable count table to recover both nominations and densities.
counts <- list()
samples <- list()
for(k in c("me1","adult","early","ac",if(phase=="all") "ub" else NULL)) {
  s <- readtab(sprintf("coding_%s_libraries.tsv",k))
  x <- subset(readtab(sprintf("me1_blocks_%s_counts.tsv.gz",k)),mode=="map30")
  stopifnot(identical(x$block,blocks$block),identical(x$id,blocks$id))
  n <- as.matrix(x[,s$key])
  counts[[k]] <- n
  samples[[k]] <- s
}
by_block <- match(interior$block,blocks$block)
tests <- list()
for(who in c("A","B")) {
  j <- if(who=="A") 1:2 else 3:4
  n <- counts$me1[by_block,]
  d <- round(rowMeans(log2(n[,j+4]+.5))-rowMeans(log2(n[,j]+.5)),10)
  h <- tapply(seq_len(nrow(n)),interior$id,function(i)i[which.max(d[i])])
  l <- tapply(seq_len(nrow(n)),interior$id,function(i)i[which.min(d[i])])
  stopifnot(all(h!=l))
  w <- subset(weights,mode=="map30"&area=="internal"&nomination==who&match=="equal")
  ii <- match(names(h),w$id)
  stopifnot(all(w$high[ii]==interior$block[h]),all(w$low[ii]==interior$block[l]))
  for(k in names(samples)){
    s <- samples[[k]]
    keep <- if(k=="me1") !s$rep%in%j else rep(TRUE,nrow(s))
    x <- counts[[k]][by_block,keep]
    density <- x/interior$bp
    ratio <- log2(colMeans(density[h,])/colMeans(density[l,]))
    data <- s[keep,]
    data$ratio <- ratio
    # Use grouping columns only if they identify variation independently.
    design <- data.frame(arm=as.integer(data$condition=="mut"))
    if(length(unique(data$collection))>1) design$date <- factor(data$collection)
    if(length(unique(data$sex))>1) design$sex <- factor(data$sex)
    fit <- lm(ratio~.,data=design)
    beta <- unname(coef(fit)["arm"])
    ci <- confint(fit,"arm")
    expected <- subset(within,area=="internal"&mode=="map30"&nomination==who&
                    match=="equal"&measure=="ratio"&readout==k)
    stopifnot(nrow(expected)==1L)
    error <- close_enough(c(expected$estimate,expected$low,expected$high),c(beta,ci))
    tests[[length(tests)+1]] <- data.frame(nomination=who,mark=k,genes=length(h),
                                   estimate=beta,low=ci[1],high=ci[2],max_error=error)
  }
}
checks <- do.call(rbind,tests)
print(checks)
write.table(checks,file=file.path(root,sprintf("me1_validation_%s_regions.tsv",phase)),sep="\t",quote=FALSE,row.names=FALSE)

