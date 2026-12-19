# investigations/polycomb/code/me1_independent.R
# Compare DESeq2 and edgeR on the same preserved midpoints. This is not a replay of dba.count on original BAMs.
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(BiocParallel))
register(SerialParam())
options(warn=1)
set.seed(418033L)
root<-file.path(Sys.getenv("PC"),"results")
input<-function(name) read.delim(file.path(root,name),check.names=FALSE)
save_text<-function(d,name){
  f<-file.path(root,name)
  stream<-if(grepl("\\.gz$",name)) gzfile(f,"wt") else file(f,"wt")
  on.exit(close(stream))
  write.table(d,stream,sep="\t",quote=FALSE,row.names=FALSE)
}
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1,args[1]%in%c("coding","ref_raw"))
scope<-args[1]
info<-input("coding_me1_libraries.tsv")
stopifnot(nrow(info)==8,identical(info$condition,rep(c("ctrl","mut"),each=4)))
info$group<-factor(info$condition,levels=c("ctrl","mut"))
info$collection<-factor(info$collection)
info$sex<-factor(info$sex)
rownames(info)<-info$key
raw<-input("coding_me1_counts.tsv.gz")
d<-raw[raw$scope==scope&raw$mode=="map30",]
ids<-if(scope=="coding"){
  g<-input("coding_genes.tsv.gz");g$id[as.logical(g$eligible)]
}else{
  g<-input("coding_references.tsv.gz");g$id[as.logical(g$reported)]
}
rownames(d)<-d$id
y<-as.matrix(d[ids,info$key])
stopifnot(!anyNA(y),all(y>=0),all(y==round(y)),identical(ids,rownames(y)))
storage.mode(y)<-"integer"
keep<-rowSums(y)>=15
depth<-info$map30
stopifnot(identical(colnames(y),info$key),all(depth>0))
reference<-input(paste0("me1_",scope,"_estimates.tsv.gz"))
summary<-list();estimates<-list();normalization<-list()
print(sessionInfo())
for (norm in c("depth","median")){
  for(model in c("group","main")){
    design0<-if(model=="group") ~group else ~collection+sex+group
    label<-paste(scope,norm,model,sep="_")
    dds<-DESeqDataSetFromMatrix(y[keep,,drop=FALSE],colData=info,design=design0)
    if(norm=="depth"){
      sizeFactors(dds)<-depth/exp(mean(log(depth)))
    }else{
      dds<-estimateSizeFactors(dds,type="ratio")
    }
    normalization[[label]]<-data.frame(model=label,key=info$key,size_factor=sizeFactors(dds))
    dds<-DESeq(dds,parallel=FALSE,quiet=TRUE,minReplicatesForReplace=Inf)
    coef_name<-"group_mut_vs_ctrl"
    stopifnot(coef_name%in%resultsNames(dds))
    r<-results(dds,name=coef_name,alpha=.05,parallel=FALSE)
    plain<-results(dds,name=coef_name,alpha=.05,cooksCutoff=FALSE,independentFiltering=FALSE,parallel=FALSE)
    stopifnot(identical(rownames(r),ids[keep]),all(is.finite(plain$pvalue)))
    fdr<-p.adjust(plain$pvalue,"BH",n=nrow(y))
    cooks<-assays(dds)[["cooks"]]
    stopifnot(identical(dim(cooks),dim(dds)))
    maximum<-apply(cooks,1,max)
    reg<-data.frame(model=label,id=rownames(r),baseMean=r$baseMean,lfc=r$log2FoldChange,
                se=r$lfcSE,raw_p=plain$pvalue,plain_bh=fdr,standard_p=r$pvalue,standard_bh=r$padj,
                max_cook=maximum)
    for(label2 in c("plain_bh","standard_bh")){
      z<-reg[[label2]]
      match_model<-reference[reference$model==paste(scope,"depth",model,sep="_"),]
      idx<-match(reg$id,match_model$id)
      stopifnot(!anyNA(idx))
      edge<-match_model$logFC[idx]
      mark<-match_model$q[idx]<.05
      flag<-!is.na(z)&z<.05
      item<-data.frame(model=label,adjustment=label2,n=nrow(y),tested=sum(keep),n_q=sum(!is.na(z)),
                 undefined_p=sum(is.na(r$pvalue)),gain=sum(flag&reg$lfc>0),loss=sum(flag&reg$lfc<0),
                 edge_depth_calls=sum(mark),both=sum(mark&flag),both_same=sum(mark&flag&(edge*reg$lfc>0)),
                 edge_pearson=cor(edge,reg$lfc),edge_rank=cor(edge,reg$lfc,method="spearman"),
                 median=median(reg$lfc),dispersion=median(dispersions(dds)))
      print(item)
      summary[[length(summary)+1]]<-item
    }
    estimates[[label]]<-reg
  }
}
save_text(do.call(rbind,summary),paste0("me1_",scope,"_deseq_summary.tsv"))
save_text(do.call(rbind,estimates),paste0("me1_",scope,"_deseq_genes.tsv.gz"))
save_text(do.call(rbind,normalization),paste0("me1_",scope,"_deseq_scales.tsv"))
