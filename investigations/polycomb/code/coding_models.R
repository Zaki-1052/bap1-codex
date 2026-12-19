# investigations/polycomb/code/coding_models.R
# Estimate relative genotype effects on identical masked gene regions and older RefSeq intervals.
suppressPackageStartupMessages(library(edgeR))
options(warn=1)
set.seed(901891L)
root <- file.path(Sys.getenv("PC"),"results")
readtab <- function(name,...) read.delim(file.path(root,name),check.names=FALSE,...)
savetab <- function(x,name) {
  out <- file.path(root,name)
  con <- if(grepl("gz$",name)) gzfile(out,"wt") else file(out,"wt")
  on.exit(close(con))
  write.table(x,con,sep="\t",row.names=FALSE,quote=FALSE)
}
roster <- function(label){
  s <- readtab(sprintf("coding_%s_libraries.tsv",label))
  n <- nrow(s)
  expected <- c(normal=4,early=8,adult=8,me1=8,ac=10,ub=12)
  stopifnot(n==expected[[label]])
  order <- if(label=="normal") c("P12","P94") else c("ctrl","mut")
  stopifnot(identical(s$condition,rep(order,each=n/2)), all(s$rep==rep(seq_len(n/2),2)))
  if(label!="normal") {
    stopifnot(all(s$collection[seq_len(n/2)]==s$collection[n/2+seq_len(n/2)]),
              all(s$sex[seq_len(n/2)]==s$sex[n/2+seq_len(n/2)]))
  }
  s$group <- as.integer(s$condition==order[2])
  s$date <- factor(s$collection)
  s$sex <- factor(s$sex)
  s$pair <- factor(s$rep)
  s
}
designs <- function(s,label,model){
  if(label=="normal" || model=="group") x <- model.matrix(~group,data=s)
  else if(model=="pair") x <- model.matrix(~pair+group,data=s)
  else if(label %in% c("early","me1","ac")) x <- model.matrix(~date+sex+group,data=s)
  else x <- model.matrix(~date+group,data=s)
  rownames(x) <- s$key
  stopifnot(qr(x)$rank==ncol(x), tail(colnames(x),1)=="group")
  x
}
estimate <- function(k,y,s,x,depth){
  stopifnot(identical(colnames(y),s$key),all(depth>0),!anyDuplicated(rownames(y)),nrow(y)>1000)
  keep <- rowSums(y)>=15
  d <- DGEList(y[keep,,drop=FALSE],lib.size=depth)
  fit <- glmQLFit(d,design=x,robust=TRUE,legacy=FALSE)
  q <- glmQLFTest(fit,coef=ncol(x))
  ans <- q$table
  stopifnot(identical(rownames(ans),rownames(d)),all(is.finite(ans$logFC)),all(is.finite(ans$PValue)),
            min(ans$PValue)>=0,max(ans$PValue)<=1,length(fit$dispersion)==1L)
  fdr <- p.adjust(ans$PValue,method="BH",n=nrow(y))
  point <- data.frame(model=k,id=rownames(ans),logFC=ans$logFC,p=ans$PValue,q=fdr)
  audit <- data.frame(model=k,n=nrow(y),fitted=sum(keep),positive=sum(ans$logFC>0),negative=sum(ans$logFC<0),
                      gain=sum(fdr<.05 & ans$logFC>0),loss=sum(fdr<.05 & ans$logFC<0),
                      median=median(ans$logFC),dispersion=fit$dispersion,shrinkage=median(fit$df.prior),
                      ql=median(fit$s2.post),df_min=min(q$df.total),df_median=median(q$df.total))
  list(point=point,audit=audit)
}
run <- function(label){
  ref <- readtab("coding_references.tsv.gz")
  genes <- readtab("coding_genes.tsv.gz")
  ids <- list(coding=genes$id[as.logical(genes$eligible)],ref_clean=ref$id[as.logical(ref$eligible)],
              ref_raw=ref$id[as.logical(ref$reported)],ref_width=ref$id[as.logical(ref$reported)])
  stopifnot(length(ids$coding)==17936,length(ids$ref_width)==19633)
  s <- roster(label)
  counts <- readtab(sprintf("coding_%s_counts.tsv.gz",label))
  settings <- data.frame(scope=c("coding","coding","coding","coding","coding","ref_clean","ref_raw","ref_width"),
                     mode=c("map30","map30","unique","mono","all","map30","map30","map30"),
                     norm=c("depth","TMM","depth","depth","depth","depth","depth","depth"),
                     design="main")
  if(label!="normal") {
    settings <- rbind(settings,data.frame(scope="coding",mode="map30",norm="depth",design=c("pair","group")))
  }
  if(!label %in% c("me1","adult")) settings <- settings[settings$scope=="coding",]
  settings$model <- paste(settings$scope,settings$mode,settings$norm,settings$design,sep="_")
  stopifnot(!anyDuplicated(settings$model))
  print(label)
  print(s[c("key","condition","age","sex","collection","map30","unique")])
  print(designs(s,label,"main"))
  fits <- list()
  norm <- list()
  for(i in seq_len(nrow(settings))) {
    z <- settings[i,]
    q <- counts[counts$scope==z$scope & counts$mode==z$mode,]
    rownames(q) <- q$id
    use <- ids[[z$scope]]
    stopifnot(all(use %in% q$id))
    q <- q[use,]
    v <- as.matrix(q[,s$key])
    stopifnot(identical(rownames(v),use),all(is.finite(v)),min(v)>=0)
    lib <- s[[z$mode]]
    if(z$norm=="TMM") lib <- lib*calcNormFactors(v,lib.size=lib,method="TMM")
    design <- designs(s,label,z$design)
    norm[[i]] <- data.frame(key=s$key,mode=z$mode,scale=z$norm,scope=z$scope,model=z$model,depth=lib)
    fits[[i]] <- estimate(z$model,v,s,design,lib)
    print(fits[[i]]$audit)
  }
  each <- function(k) do.call(rbind,lapply(fits,function(a) a[[k]]))
  savetab(each("point"),sprintf("coding_%s_models.tsv.gz",label))
  savetab(each("audit"),sprintf("coding_%s_overview.tsv",label))
  savetab(do.call(rbind,norm),sprintf("coding_%s_offsets.tsv",label))
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1,args[1] %in% c("normal","me1","adult","early","ac","ub"))
print(sessionInfo())
run(args[1])
