# investigations/polycomb/code/me1_variability.R
# Separate date, sex, normalization and library influence in the Bap1 H3K27me1 analysis.
suppressPackageStartupMessages(library(edgeR))
options(warn=1)
set.seed(871443L)
base <- file.path(Sys.getenv("PC"),"results")
tab <- function(name) read.delim(file.path(base,name),check.names=FALSE)
save_tsv <- function(v,path){
  dst <- file.path(base,path)
  con <- if(grepl("\\.gz$",path)) gzfile(dst,"wt") else file(dst,"wt")
  on.exit(close(con))
  write.table(v,con,sep="\t",quote=FALSE,row.names=FALSE)
}

info <- tab("coding_me1_libraries.tsv")
info$group <- as.integer(info$condition=="mut")
info$date <- as.integer(info$collection=="2024-10-25")
info$female <- as.integer(info$sex=="female")
info$block <- paste(info$collection,info$sex)
stopifnot(nrow(info)==8, identical(info$group,rep(0:1,each=4)),
          identical(info$rep,rep(1:4,2)), identical(info$age,rep(c("P63","P63","P78","P78"),2)),
          identical(info$date,rep(c(0L,0L,1L,1L),2)), identical(info$female,rep(c(0L,1L,0L,0L),2)))
balanced <- table(info$block,info$condition)
stopifnot(all(balanced[,1]==balanced[,2]),sum(balanced)==8)
print(info[c("key","age","condition","collection","sex","rep","block")])
print(balanced)

source_counts <- tab("coding_me1_counts.tsv.gz")
get_data <- function(scope,mode="map30"){
  if(scope=="coding"){
    a <- tab("coding_genes.tsv.gz")
    ids <- a$id[as.logical(a$eligible)]
  } else {
    a <- tab("coding_references.tsv.gz")
    ids <- a$id[as.logical(a$reported)]
  }
  t <- source_counts[source_counts$scope==scope&source_counts$mode==mode,]
  stopifnot(!anyDuplicated(t$id),all(ids%in%t$id))
  rownames(t)<-t$id
  m<-as.matrix(t[ids,info$key])
  stopifnot(!anyNA(m),all(m>=0),all(m==round(m)),identical(rownames(m),ids))
  m
}
labels <- list()
label_grid <- expand.grid(A=c(1,5),B=c(2,6),C=seq_len(6))
# Two possible P63 male assignments, two P63 female, six P78 male.
# No P78 females are recorded. P78 animals are not assumed to form pairs.
for(i in seq_len(nrow(label_grid))){
  q<-label_grid[i,]
  picked<-c(q$A,q$B,combn(c(3,4,7,8),2)[,q$C])
  labels[[i]]<-as.integer(1:8%in%picked)
  stopifnot(all(table(info$block,labels[[i]])==balanced))
}
stopifnot(length(labels)==24, sum(vapply(labels,identical,logical(1),info$group))==1)
roster <- data.frame(assignment=seq_along(labels),original=vapply(labels,identical,logical(1),info$group),
                     t(do.call(cbind,labels)))
colnames(roster)[3:10]<-info$key
save_tsv(roster,"me1_label_design.tsv")
print(sessionInfo())

design <- function(m,rule){
  if(rule=="main") x <- model.matrix(~date+female+group,data=m)
  else if(rule=="collection") x <- model.matrix(~date+group,data=m)
  else if(rule=="group") x <- model.matrix(~group,data=m)
  else if(rule=="interaction") x <- model.matrix(~date+female+group+date:group,data=m)
  else if(rule=="P63") x <- model.matrix(~female+group,data=m)
  else if(rule=="P78") x <- model.matrix(~group,data=m)
  else stop("Unknown design")
  rownames(x)<-m$key
  stopifnot(qr(x)$rank==ncol(x),nrow(x)>ncol(x))
  x
}

fit_comparison <- function(y,meta,assay,method,rule,id,omit="",strong=TRUE,store=TRUE){
  stopifnot(identical(colnames(y),meta$key))
  total <- meta$map30
  factors <- if(method=="TMM") calcNormFactors(y,lib.size=total) else rep(1,ncol(y))
  adjusted <- total*factors
  keep <- rowSums(y)>=15
  d <- DGEList(counts=y[keep,,drop=FALSE], lib.size=adjusted)
  x <- design(meta,rule)
  fit <- glmQLFit(d,design=x,legacy=FALSE,robust=TRUE)
  q <- glmQLFTest(fit,coef=ncol(x))$table
  stopifnot(identical(rownames(q),rownames(d)),all(is.finite(q$PValue)),all(is.finite(q$logFC)))
  fdr <- p.adjust(q$PValue,method="BH",n=nrow(y))
  extreme <- rep(NA_real_,length(fdr))
  if(strong){
    z <- glmTreat(fit,coef=ncol(x),lfc=0.5,null="worst.case")$table
    stopifnot(identical(rownames(z),rownames(q)),all(is.finite(z$PValue)))
    extreme <- p.adjust(z$PValue,method="BH",n=nrow(y))
  }
  name <- paste(assay,method,id,sep="_")
  audit <- data.frame(model=name,assay=assay,norm=method,design=rule,estimate=tail(colnames(x),1),omit=omit,
         n=nrow(y),kept=sum(keep),samples=ncol(y),residual_df=nrow(x)-ncol(x),dispersion=fit$dispersion,
         ql_median=median(fit$s2.post),df_prior=median(fit$df.prior),median=median(q$logFC),median_abs=median(abs(q$logFC)),
         gain=sum(q$logFC>0&fdr<.05),loss=sum(q$logFC<0&fdr<.05),n_sig=sum(fdr<.05),
         gain_half=sum(q$logFC>0&extreme<.05),loss_half=sum(q$logFC<0&extreme<.05))
  cat(name,"fit",sum(keep),"significant",sum(fdr<.05),"dispersion",fit$dispersion,"\n")
  if(!store)return(audit)
  values <- data.frame(model=name,id=rownames(q),logFC=q$logFC,p=q$PValue,q=fdr,q_above_half=extreme)
  offsets<-data.frame(model=name,key=meta$key,depth=total,factor=factors,effective=adjusted)
  list(audit=audit,values=values,offsets=offsets)
}

args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1,args[1]%in%c("coding","ref_raw","labels_depth","labels_TMM"))
task <- args[1]
if(task%in%c("coding","ref_raw")){
  y<-get_data(task)
  fits<-list()
  for(k in c("depth","TMM")){
    for(v in c("main","group","collection","interaction","P63","P78")){
      ok <- if(v%in%c("P63","P78")) info$age==v else rep(TRUE,8)
      fits[[length(fits)+1]] <- fit_comparison(y[,ok,drop=FALSE],info[ok,],task,k,v,v)
    }
    if(task=="coding"){
      for(j in 1:8){
        fits[[length(fits)+1]] <- fit_comparison(y[,-j],info[-j,],task,k,"main",paste0("omit",j),
                                                omit=info$key[j],strong=FALSE)
      }
    }
  }
  result<-do.call(rbind,lapply(fits,function(a)a$values))
  summary<-do.call(rbind,lapply(fits,function(a)a$audit))
  offsets<-do.call(rbind,lapply(fits,function(a)a$offsets))
  previous<-tab("coding_me1_models.tsv.gz")
  for(scale in if(task=="coding") c("depth","TMM") else "depth"){
    a<-previous[previous$model==paste(task,"map30",scale,"main",sep="_"),]
    b<-result[result$model==paste(task,scale,"main",sep="_"),]
    stopifnot(nrow(a)>10000,identical(a$id,b$id),max(abs(a$logFC-b$logFC))<1e-7,
              max(abs(a$q-b$q))<1e-6)
    cat("Previous primary verified",task,scale,nrow(a),"\n")
  }
  save_tsv(result,paste0("me1_",task,"_estimates.tsv.gz"))
  save_tsv(summary,paste0("me1_",task,"_designs.tsv"))
  save_tsv(offsets,paste0("me1_",task,"_offsets.tsv"))
} else {
  y<-get_data("coding")
  scale <- sub("labels_","",task)
  output<-list()
  for (i in seq_along(labels)){
    m<-info
    m$group<-labels[[i]]
    z<-fit_comparison(y,m,"coding",scale,"main",paste0("allocation",i),strong=FALSE,store=FALSE)
    z$assignment<-i
    z$original<-roster$original[i]
    z$true_mutants<-sum(m$group*info$group)
    output[[i]]<-z
  }
  result<-do.call(rbind,output)
  previous<-tab("me1_coding_designs.tsv")
  stopifnot(result$n_sig[result$original]==previous$n_sig[previous$model==paste0("coding_",scale,"_main")])
  print(result[c("assignment","original","true_mutants","n_sig","gain","loss","dispersion")])
  save_tsv(result,paste0("me1_",task,".tsv"))
}
