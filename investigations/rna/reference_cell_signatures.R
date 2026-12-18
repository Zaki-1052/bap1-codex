#!/usr/bin/env Rscript
# research/investigations/rna/reference_cell_signatures.R
# External published adult cerebellar nuclear RNA specificity ranks (Xu 2018)
# define markers independent of our genotype data. Test expression score differences.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
out <- args[1]
reference <- args[2]
write_tsv <- function(x,name)write.table(x,file.path(out,paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
rank <- read.delim(file.path(reference,"xu_si_mouse.tsv"))
stopifnot(!anyDuplicated(rank$Gene))
meta <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
mapping <- read.delim(file.path(out,"adult_workbook_te_library_matches.tsv"))
sex <- read.delim(file.path(out,"workbook_sex_rna_checks.tsv"))
sources <- c("adult","adult_te","p12_tads","p12_early_modality")
if(file.exists(file.path(out,"salmon_p12_original_only_unadjusted_normalized_counts.tsv"))) sources <- c(sources,"salmon_p12_original_only")
if(file.exists(file.path(out,"salmon_p12_unadjusted_normalized_counts.tsv")))sources <- c(sources,"salmon_p12")
if(file.exists(file.path(out,"salmon_adult_unadjusted_normalized_counts.tsv")))sources <- c(sources,"salmon_adult")
classes <- setdiff(names(rank),"Gene")
panels <- list()
for(n in c(50,100,200)){
  for(cl in classes){
    marker <- rank[order(rank[[cl]],rank$Gene),][seq_len(n),]
    panels[[paste(cl,n)]] <- data.frame(cell_class=cl,top_n=n,gene_symbol=marker$Gene,si_rank=marker[[cl]])
  }
}
signature <- do.call(rbind,panels)
write_tsv(signature,"xu_reference_marker_signatures")
models <- list()
library_scores <- list()
marker_status <- list()
for(source in sources){
  if(grepl("^salmon",source)){
    x <- read.delim(file.path(out,paste0(source,"_unadjusted_normalized_counts.tsv")))
    ann <- read.delim(file.path(out,"gencode_vM10_genes_bed_coordinates.tsv"))
    x$gene_symbol <- ann$gene_symbol[match(x$gene_id,ann$gene_id)]
    columns <- grep("^SRR",names(x),value=TRUE)
  }else{
    x <- read.delim(file.path(out,paste0(source,"_genes.tsv")))
    columns <- if(source=="adult_te")grep("^normalized_",names(x),value=TRUE) else grep("ctrl|mut",names(x),value=TRUE)
  }
  x <- x[!is.na(x$gene_symbol) & !duplicated(x$gene_symbol) & !duplicated(x$gene_symbol,fromLast=TRUE),]
  counts <- as.matrix(x[,columns])
  rownames(counts) <- x$gene_symbol
  adult <- source %in% c("adult","adult_te","salmon_adult")
  if(source=="adult_te") m <- meta[match(sub("^normalized_","",columns),meta$public_name),] else
    if(source=="adult")m <- mapping[match(columns,mapping$workbook_sample),] else
      if(grepl("^salmon",source)) m <- meta[match(columns,meta$accession),] else{
        s <- sex[sex$source==source,]
        m <- s[match(columns,s$workbook_sample),]
        m$condition <- ifelse(grepl("mut",columns),"mut","ctrl")
        m$sex <- m$rna_inferred_sex
        if(source=="p12_tads" && all(tolower(m$sex_matches_proposed_metadata)=="true"))m$age_days <- m$metadata_age_days
      }
  m$condition <- factor(tolower(m$condition),levels=c("ctrl","mut"))
  if(!is.null(m$age_days)) m$age <- factor(m$age_days)
  if(adult)m$stratum <- interaction(m$age_days,m$sex,m$birth_date,m$collection_date,drop=TRUE)
  adjusted <- if(adult)y~stratum+condition else if(!is.null(m$age)) y~sex+age+condition else y~sex+condition
  for(n in c(50,100,200)){
    # Keep eligibility decisions explicit. Also evaluate two matching
    # implementations on shared subsets post hoc when comparing scores.
    for(cl in classes){
      panel <- signature[signature$top_n==n & signature$cell_class==cl,]
      mat <- counts[match(panel$gene_symbol,rownames(counts)),,drop=FALSE]
      det <- apply(mat,1,function(z)all(is.finite(z))&&mean(z)>=10&&mean(z>0)>=.5)
      marker_status[[paste(source,cl,n)]] <- data.frame(source=source,panel,eligible=det)
      if(sum(det)<5)next
      z <- log2(mat[det,,drop=FALSE]+1)
      m$y <- colMeans(z-rowMeans(z))
      library_scores[[paste(source,cl,n)]] <- data.frame(source=source,cell_class=cl,top_n=n,
        sample=columns,condition=m$condition,score=m$y,n_markers=sum(det))
      for(model in c("unadjusted","adjusted")){
        fit <- lm(if(model=="unadjusted") y~condition else adjusted,m)
        c <- summary(fit)$coefficients["conditionmut",]
        ci <- confint(fit,"conditionmut")
        models[[paste(source,cl,n,model)]] <- data.frame(source=source,cell_class=cl,top_n=n,
          n_markers=sum(det),model=model,log2_effect=unname(c[1]),se=unname(c[2]),pvalue=unname(c[4]),
          ci95_low=ci[1],ci95_high=ci[2],residual_df=fit$df.residual)
      }
    }
  }
}
r <- do.call(rbind,models)
r$padj_classes <- ave(r$pvalue,interaction(r$source,r$top_n,r$model),FUN=function(x)p.adjust(x,"BH"))
write_tsv(r,"xu_reference_signature_effects")
write_tsv(do.call(rbind,library_scores),"xu_reference_signature_scores")
write_tsv(do.call(rbind,marker_status),"xu_reference_marker_eligibility")
