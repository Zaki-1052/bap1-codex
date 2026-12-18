#!/usr/bin/env Rscript
# investigations/noncg/code/edge_sensitivity.R
# Independent re-fit of lab edgeR analysis, then sensitivity to technical covariates.
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})
setDTthreads(1L)
options(warn=1)
base_out <- file.path(Sys.getenv("DEST"),"results")
if (identical(Sys.getenv("NONCG_EDGER"),"historical")) {
  stopifnot(as.character(packageVersion("edgeR"))=="4.0.16",as.character(packageVersion("limma"))=="3.58.1")
  out <- file.path(base_out,"original_edge")
} else {
  stopifnot(as.character(packageVersion("edgeR"))=="4.4.0",as.character(packageVersion("limma"))=="3.62.1")
  out <- base_out
}
dir.create(out,showWarnings=FALSE)
em <- Sys.getenv("EM")
meta <- fread(file.path(base_out,"deep_meta.tsv"))
meta[, genotype := factor(genotype,levels=c("ctrl","mut"))]
meta[, sex := factor(sex)]
meta[, suffix := factor(suffix)]
meta[, pUC_CH := puc19_ch_rate]
meta[, pUC_CG := puc19_cpg_rate]
meta[, log_mapped := log(total_mapped)]
stopifnot(nrow(meta)==8, all(table(meta$genotype,meta$sex,meta$suffix)==1))
cat("R package sources\n")
print(find.package(c("edgeR","limma","data.table","statmod")))
print(sessionInfo())
ids <- meta$sample_id
g <- fread(file.path(em,"data","gene_bodies.protein_coding.bed"),header=FALSE,
           col.names=c("chr","start","end","gene_name","gene_id","strand","gene_type","gene_length"))
stopifnot(!anyDuplicated(g$gene_id))
get_counts <- function(context){
  dir <- file.path(em,"results",if(context=="CA")"ca" else "","02_aggregate","aggregated")
  tabs <- lapply(ids,function(s){
    d <- fread(file.path(dir,paste0(s,"_genebody_mch.tsv")))
    stopifnot(identical(d$gene_id,g$gene_id),identical(d$chr,g$chr),
              identical(d$start,g$start),identical(d$end,g$end))
    d
  })
  build <- function(col) {
    z <- do.call(cbind,lapply(tabs,function(tab) as.numeric(tab[[col]])))
    dimnames(z) <- list(g$gene_id,ids)
    z
  }
  list(M=build("meth_reads"),N=build("total_coverage"),S=build("n_ch_sites"))
}
ch <- get_counts("CH")
ca <- get_counts("CA")
cy <- Map("-",ch,ca)
cfg <- list(lambda=~genotype+sex+lambda,
            unadjusted=~genotype+sex,
            lambda_suffix=~genotype+sex+lambda+suffix,
            suffix=~genotype+sex+suffix,
            lambda_depth=~genotype+sex+lambda+log_mapped,
            plasmid_CH=~genotype+sex+pUC_CH,
            lambda_plasmid_CG=~genotype+sex+lambda+pUC_CG)
results <- list()
for (k in c("CH","CA","CY")) {
  s <- switch(k,CH=ch,CA=ca,CY=cy)
  meta[,lambda:=get(paste0("lambda_",tolower(k),"_rate"))]
  keep <- apply(s$S,1,min)>=100L & apply(s$N,1,min)>=2500L
  stopifnot(all(s$M<=s$N),min(s$M)>=0)
  fitq <- function(formula,subset=rep(TRUE,8)) {
    y <- DGEList(counts=s$M[keep,subset,drop=FALSE])
    y$offset <- log(s$N[keep,subset,drop=FALSE])
    design <- model.matrix(formula,data=meta[subset])
    stopifnot(qr(design)$rank==ncol(design))
    y <- estimateDisp(y,design,robust=TRUE)
    fit <- glmQLFit(y,design)
    test <- glmQLFTest(fit,coef="genotypemut")
    z <- test$table
    stopifnot(identical(rownames(z),g$gene_id[keep]),all(is.finite(z$PValue)),all(is.finite(z$logFC)))
    qc <- data.table(id=rownames(z),beta=z$logFC,p=z$PValue,fdr=p.adjust(z$PValue,"BH"))
    X <- design[,setdiff(colnames(design),"genotypemut"),drop=FALSE]
    gen <- design[,"genotypemut"]
    attr(qc,"vif") <- sum((gen-mean(gen))^2)/sum(qr.resid(qr(X),gen)^2)
    qc
  }
  tab <- data.table(gene_id=g$gene_id[keep])
  for (nm in names(cfg)){
    cat("Starting",k,nm,"\n")
    q <- fitq(cfg[[nm]])
    if (nm=="lambda") {
      base <- q
      if(k!="CY") {
        prior <- fread(file.path(em,"results",if(k=="CA")"ca" else "",
                                   "03_differential","mch_differential_results.tsv"))
        idx <- match(q$id,prior$gene_id)
        stopifnot(!anyNA(idx),nrow(prior)==length(idx))
        delta <- abs(q$beta-prior$edger_logFC[idx])
        print(data.table(context=k,max_abs_logFC=max(delta),median_abs_logFC=median(delta),
                 max_abs_FDR=max(abs(prior$edger_fdr[idx]-q$fdr)),n_FDR_disagree=sum((q$fdr<.05)!=(prior$edger_fdr[idx]<.05))))
      }
    }
    tab[,(paste0(nm,"_logFC")):=q$beta]
    tab[,(paste0(nm,"_FDR")):=q$fdr]
    results[[paste(k,nm)]] <- data.table(context=k,method=nm,n=nrow(q),n_positive=sum(q$beta>0),
           n_sig_pos=sum(q$fdr<.05 & q$beta>0),n_sig_neg=sum(q$fdr<.05 & q$beta<0),
           n_sig_pos_among_lambda_pos=sum(base$fdr<.05 & base$beta>0 & q$fdr<.05 & q$beta>0),
           n_sig_neg_among_lambda_neg=sum(base$fdr<.05 & base$beta<0 & q$fdr<.05 & q$beta<0),
           median_logFC=median(q$beta),rho_with_lambda=cor(q$beta,base$beta,method="spearman"),
           genotype_vif=attr(q,"vif"),lambda_gc=median(qchisq(q$p,1,lower.tail=FALSE))/qchisq(.5,1))
  }
  fwrite(tab,file.path(out,paste0("edge_",k,".tsv.gz")),sep="\t",compress="gzip")
}
d <- rbindlist(results)
print(d)
fwrite(d,file.path(out,"edge_sensitivity.tsv"),sep="\t")
