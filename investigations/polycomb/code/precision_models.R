# investigations/polycomb/code/precision_models.R
# One model for changes, a second for the H3K27me3 level relative to a positive reference.
suppressPackageStartupMessages(library(edgeR))
options(warn=1)
set.seed(343719L)
root <- file.path(Sys.getenv('PC'), 'results')
storage <- file.path(Sys.getenv('PCWORK'), 'raw_models')
readtab <- function(name,where=root) read.delim(file.path(where,name),check.names=FALSE)
save_tab <- function(x,name) {
  path <- file.path(root,name)
  handle <- if (grepl('gz$',name)) gzfile(path,'wt') else file(path,'wt')
  on.exit(close(handle))
  write.table(x,handle,sep='\t',quote=FALSE,row.names=FALSE)
}
rawdata <- function(stage,mode,population,samples){
  f <- sprintf('raw_%s_%s_%s.tsv.gz',stage,population,mode)
  d <- readtab(f)
  y <- as.matrix(d[,samples$key])
  stopifnot(!anyDuplicated(d$landmark), identical(colnames(y),samples$key), all(is.finite(y)), min(y)>=0)
  rownames(y) <- d$landmark
  list(y=y,regions=d[,!names(d)%in%samples$key])
}
get_samples <- function(stage){
  z <- readtab(sprintf('raw_%s_samples.tsv',stage))
  stopifnot(nrow(z)==8, all(z$condition==rep(c('ctrl','mut'),4)), all(z$rep==rep(seq_len(4),each=2)))
  z$condition <- factor(z$condition,levels=c('ctrl','mut'))
  z$date <- factor(z$collection_date)
  z$sex <- factor(z$sex)
  z$pair <- factor(z$rep)
  z$stage <- stage
  z
}
normalize <- function(stage,mode,samples){
  bg <- readtab(sprintf('%s_background_%s.tsv.gz',stage,mode),storage)
  stopifnot(nrow(bg)==191429, all((bg$end-bg$start)==10000))
  depth <- samples[[mode]]
  tmm <- calcNormFactors(as.matrix(bg[,samples$key]),lib.size=depth,method='TMM',doWeighting=FALSE)
  ref <- rawdata(stage,mode,'reference',samples)
  base <- !as.logical(ref$regions$held)
  clean <- base & !as.logical(ref$regions$near_active)
  stopifnot(sum(base)==11393, sum(clean)>10000)
  median1 <- apply(ref$y[base,],2,median)
  median2 <- apply(ref$y[clean,],2,median)
  stopifnot(min(median1)>0,min(median2)>0)
  scale_to_depth <- function(v) v/exp(mean(log(v/depth)))
  norm <- data.frame(stage=stage,mode=mode,key=samples$key,depth=depth,tmm=tmm*depth,
                     historical=scale_to_depth(median1),historical_disjoint=scale_to_depth(median2),
                     median_ref=median1,median_disjoint=median2)
  normalized <- sweep(ref$y,2,median1,'/')
  thresholds <- do.call(rbind,lapply(list('primary','disjoint'),function(kind) {
    flag <- if(kind=='primary') base else clean
    normalized <- sweep(ref$y[flag,],2,if(kind=='primary') median1 else median2,'/')
    values <- rowMeans(normalized[,samples$condition=='ctrl'])
    cuts <- c(.05,.1,.25,.5)
    data.frame(stage=stage,mode=mode,reference=kind,n=sum(flag),quantile=cuts,
               cutoff=as.numeric(quantile(values,cuts)))
  }))
  print(norm)
  print(thresholds)
  list(norm=norm,threshold=thresholds)
}
design_for <- function(s,which) {
  if(which=='date') x <- model.matrix(~date+condition,data=s)
  else if(which=='date_sex') x <- model.matrix(~date+sex+condition,data=s)
  else if(which=='pair') x <- model.matrix(~pair+condition,data=s)
  else if(which=='unpaired') x <- model.matrix(~condition,data=s)
  else if(which=='interaction') {
    # Dates are specific to each age. Their intercepts absorb the age main effect.
    date <- factor(s$collection_date)
    stopifnot(nlevels(date)==5)
    x <- cbind(model.matrix(~0+date),earlyMale=as.numeric(s$stage=='early' & s$sex=='male'),
               mutant=as.numeric(s$condition=='mut'),
               extraAdult=as.numeric(s$stage=='adult' & s$condition=='mut'))
  } else stop(which)
  rownames(x) <- s$key
  stopifnot(qr(x)$rank==ncol(x), ncol(x)<nrow(x), tail(colnames(x),1)==if(which=='interaction') 'extraAdult' else 'conditionmut')
  x
}
# Multiple tests refer to summit windows. Keep untested windows in the multiplicity denominator.
adjust <- function(p,n) p.adjust(p,method='BH',n=n)
probes <- function(fit,q) {
  stopifnot(all(is.finite(fit$s2.post)),min(fit$s2.post)>0,all(is.finite(q$table$PValue)),
            min(q$table$PValue)>=0, max(q$table$PValue)<=1)
  data.frame(n=nrow(q$table),nb=fit$dispersion,ql_mean=fit$average.ql.dispersion,
             ql_median=median(fit$s2.post),df_prior=median(fit$df.prior),df=median(q$df.total),
             min_df=min(q$df.total))
}
changes <- function(y,s,lib,model,filter,stage,mode,population,normal){
  stopifnot(identical(colnames(y),s$key),all(is.finite(lib)),min(lib)>0)
  x <- design_for(s,model)
  keep <- switch(filter,pooled=rowSums(y)>=15,strict=filterByExpr(y,group=s$condition,lib.size=lib),
                 positive=rowSums(y)>0,stop('unknown filter'))
  if(model=='interaction') {
    # Do not include windows with one nearly unobserved age for the change-of-change test.
    keep <- keep & rowSums(y[,s$stage=='early'])>=15 & rowSums(y[,s$stage=='adult'])>=15
  }
  stopifnot(sum(keep)>100)
  d <- DGEList(y[keep,,drop=FALSE],lib.size=lib)
  fit <- glmQLFit(d,design=x,legacy=FALSE,robust=TRUE)
  q <- glmQLFTest(fit,coef=ncol(x))
  strong <- glmTreat(fit,coef=ncol(x),lfc=1,null='worst.case')
  stopifnot(identical(rownames(q$table),rownames(y)[keep]),all(is.finite(strong$table$PValue)))
  stopifnot(max(abs(strong$table$logFC-q$table$logFC))<1e-5)
  key <- data.frame(stage=stage,mode=mode,population=population,scale=normal,model=model,filter=filter)
  tab <- data.frame(key[rep(1,sum(keep)),],landmark=rownames(y)[keep],q$table,
                    FDR=adjust(q$table$PValue,nrow(y)),p_twofold=strong$table$PValue,
                    fdr_twofold=adjust(strong$table$PValue,nrow(y)),df=q$df.total,ql=fit$s2.post)
  info <- cbind(key,probes(fit,q),n_total=nrow(y),positive=sum(tab$logFC>0),gain=sum(tab$logFC>0 & tab$FDR<0.05),
                loss=sum(tab$logFC<0 & tab$FDR<0.05),gain2=sum(tab$logFC>0 & tab$fdr_twofold<0.05),
                loss2=sum(tab$logFC<0 & tab$fdr_twofold<0.05))
  print(info)
  list(info=info,tab=tab)
}
levels_vs_reference <- function(y,s,mode,norm,quantile,benchmark='primary') {
  # Full fit with one unconstrained log mean per condition, no batch terms.
  # Removing the mutant coefficient fixes each mutant expectation to the specified positive benchmark.
  # This fits the same model as a genotype indicator with an intercept, parameterized to test the endpoint.
  cuts <- norm$threshold
  cutoff <- cuts$cutoff[cuts$reference==benchmark & cuts$quantile==quantile]
  stopifnot(length(cutoff)==1,cutoff>0)
  reference <- if (benchmark=='primary') norm$norm$median_ref else norm$norm$median_disjoint
  expected <- cutoff*reference
  x <- cbind(ctrl=as.numeric(s$condition=='ctrl'),mut=as.numeric(s$condition=='mut'))
  keep <- rowSums(y)>=15
  rownames(x) <- s$key
  use <- y[keep,,drop=FALSE]
  fit <- glmQLFit(use,design=x,offset=log(expected),legacy=FALSE,robust=TRUE)
  q <- glmQLFTest(fit,coef='mut')
  stopifnot(identical(rownames(q$table),rownames(use)))
  # Independent check on this reparameterization, evaluating the NB log-likelihood directly.
  m <- s$condition=='mut'
  exp0 <- matrix(rep(expected[m],each=nrow(use)),nrow(use))
  exp1 <- fit$fitted.values[,m]
  phi <- fit$dispersion/fit$average.ql.dispersion
  stopifnot(length(phi)==1,phi>=0)
  loglike <- function(mu) {
    if(phi==0) return(dpois(use[,m],lambda=mu,log=TRUE))
    dnbinom(use[,m],mu=mu,size=1/phi,log=TRUE)
  }
  lr <- 2*rowSums(loglike(exp1)-loglike(exp0))
  delta <- max(abs(lr-q$table$F*fit$s2.post)/(1+abs(lr)))
  stopifnot(delta<0.001)
  signed <- fit$unshrunk.coefficients[,'mut']
  lev <- exp(signed)*cutoff
  lev[rowSums(use[,m])==0] <- 0
  check <- sweep(exp1,2,reference[m],'/')
  stopifnot(max(abs(check-lev))<1e-6)
  key <- data.frame(stage=s$stage[1],mode=mode,reference=benchmark,quantile=quantile,cutoff=cutoff)
  tab <- data.frame(key[rep(1,nrow(use)),],landmark=rownames(use),level=lev,
                    p=q$table$PValue,FDR=adjust(q$table$PValue,nrow(y)))
  summary <- cbind(key,probes(fit,q),n_total=nrow(y),max_lr_error=delta,
                   below=sum(tab$level<cutoff & tab$FDR<.05),above=sum(tab$level>cutoff & tab$FDR<.05))
  print(summary)
  list(info=summary,tab=tab)
}
save_fits <- function(fits,name){
  stopifnot(length(fits)>0)
  save_tab(do.call(rbind,lapply(fits, function(x)x$tab)),paste0(name,'.tsv.gz'))
  save_tab(do.call(rbind,lapply(fits, function(x)x$info)),paste0(name,'_qc.tsv'))
}
run <- function(stage) {
  s <- get_samples(stage)
  settings <- list()
  threshold <- list()
  models <- list()
  levels <- list()
  for(mode in c('map30','unique')) {
    f <- normalize(stage,mode,s)
    settings[[mode]] <- f$norm
    threshold[[mode]] <- f$threshold
    for(population in c('active','historic')) {
      y <- rawdata(stage,mode,population,s)$y
      choices <- data.frame(norm=c('depth','depth','depth','depth','depth','tmm','historical','historical_disjoint'),
                            model=c('date','unpaired','pair','date','date','date','date','date'),
                            filter=c('pooled','pooled','pooled','strict','positive','pooled','pooled','pooled'))
      if(stage=='early') choices <- rbind(choices,data.frame(norm='depth',model='date_sex',filter='pooled'))
      if(mode=='unique') choices <- choices[choices$model=='date' & choices$filter=='pooled',]
      if(population=='historic') choices <- choices[choices$model=='date' & choices$filter=='pooled' & choices$norm!='historical_disjoint',]
      for(i in seq_len(nrow(choices))) {
        a <- choices[i,]
        models[[length(models)+1]] <- changes(y,s,f$norm[[a$norm]],a$model,a$filter,stage,mode,population,a$norm)
      }
      if(population=='active') {
        for(q in c(.05,.10,.25)) levels[[length(levels)+1]] <- levels_vs_reference(y,s,mode,f,q)
        levels[[length(levels)+1]] <- levels_vs_reference(y,s,mode,f,.1,'disjoint')
      }
    }
  }
  save_tab(do.call(rbind,settings),sprintf('raw_%s_normalization.tsv',stage))
  save_tab(do.call(rbind,threshold),sprintf('raw_%s_thresholds.tsv',stage))
  save_fits(models,sprintf('raw_%s_change',stage))
  save_fits(levels,sprintf('raw_%s_level',stage))
}
age_interaction <- function(){
  a <- get_samples('early')
  b <- get_samples('adult')
  s <- rbind(a,b)
  offsets <- rbind(readtab('raw_early_normalization.tsv'),readtab('raw_adult_normalization.tsv'))
  fits <- list()
  for(mode in c('map30','unique')) {
    d <- offsets[offsets$mode==mode,]
    stopifnot(identical(d$key,s$key))
    p <- rawdata('early',mode,'active',a)$y
    q <- rawdata('adult',mode,'active',b)$y
    stopifnot(identical(rownames(p),rownames(q)))
    for(scale in c('depth','tmm','historical')){
      fits[[length(fits)+1]] <- changes(cbind(p,q),s,d[[scale]],'interaction','pooled',
                                        'adult_minus_P12',mode,'active',scale)
    }
  }
  save_fits(fits,'raw_interaction')
}
args <- commandArgs(trailingOnly=TRUE)
print(sessionInfo())
stopifnot(length(args)==1,args[1]%in%c('early','adult','interaction'))
if (args[1]=='interaction') age_interaction() else run(args[1])
