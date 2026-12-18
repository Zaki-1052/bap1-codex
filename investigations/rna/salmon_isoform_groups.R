#!/usr/bin/env Rscript
# research/investigations/rna/salmon_isoform_groups.R
# Group annotated complete DNMT3A and TET3 transcript families in the
# public Salmon data. Tet1-short is absent from this old index and cannot
# be quantified as an annotated distinct group.
suppressPackageStartupMessages({library(tximport);library(DESeq2)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
out <- args[1]
quant_dir <- args[2]
stage <- args[3]
stopifnot(stage %in% c("p12","adult","all","p12_original_only"))
write_tsv <- function(x,name){
  write.table(x,file.path(out,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
m <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
if(stage=="p12_original_only"){
  src <- read.delim(file.path(out,"public_rnaseq_samples.tsv"))
  m <- m[m$accession %in% src$accession[src$route=="public_original_fastq" & src$stage=="p12"],]
}else if(stage!="all")m <- m[m$stage==stage,]
rownames(m) <- m$accession
m$condition <- factor(m$condition,levels=c("ctrl","mut"))
m$sex <- factor(m$sex)
m$age <- factor(m$age_days)
m$stratum <- interaction(m$age,m$sex,m$birth_date,m$collection_date,drop=TRUE)
files <- setNames(file.path(quant_dir,m$accession,"quant.sf"),m$accession)
stopifnot(all(file.exists(files)))
tx <- read.delim(file.path(out,"gencode_vM10_transcript_gene.tsv"))
d3a <- read.delim(file.path(out,"dnmt3a_transcript_annotation.tsv"))
tet <- read.delim(file.path(out,"tet_isoform_annotation.tsv"))
d3a_long <- d3a$transcript_id[tolower(d3a$long_full_length)=="true"]
d3a_short <- d3a$transcript_id[tolower(d3a$short_full_length)=="true"]
tet3_long <- tet$transcript_id[tet$gene=="Tet3" & tet$coding_aa==1803]
tet3_short <- tet$transcript_id[tet$gene=="Tet3" & tet$coding_aa==1668]
stopifnot(length(d3a_long)==2,length(d3a_short)==2,length(tet3_long)==1,length(tet3_short)==1)
tx$feature <- tx$gene_id
tx$feature[tx$gene_symbol=="Dnmt3a"] <- "Dnmt3a_other_annotated"
tx$feature[tx$gene_symbol=="Tet3"] <- "Tet3_other_annotated"
tx$feature[tx$transcript_id %in% d3a_long] <- "Dnmt3a_full_length_908aa"
tx$feature[tx$transcript_id %in% d3a_short] <- "Dnmt3a_short_689aa"
tx$feature[tx$transcript_id %in% tet3_long] <- "Tet3_full_length_1803aa"
tx$feature[tx$transcript_id %in% tet3_short] <- "Tet3_short_1668aa"
special <- unique(tx$feature[tx$gene_symbol %in% c("Dnmt3a","Tet3")])
write_tsv(tx[tx$gene_symbol %in% c("Dnmt3a","Tet3"),],"salmon_isoform_transcript_groups")
x <- tximport(files,type="salmon",tx2gene=tx[,c("transcript_id","feature")],countsFromAbundance="no")
stopifnot(identical(colnames(x$counts),m$accession))
for(field in c("counts","abundance","length")){
  z <- x[[field]][intersect(special,rownames(x[[field]])),,drop=FALSE]
  write_tsv(data.frame(feature=rownames(z),z,check.names=FALSE),paste0("salmon_",stage,"_isoform_groups_",field))
}
summ <- list()
for(age in intersect(c("p12","adult"),unique(m$stage))){
  m1 <- droplevels(m[m$stage==age,])
  xx <- x
  for(field in c("counts","abundance","length"))xx[[field]] <- x[[field]][,m1$accession,drop=FALSE]
  for(model in c("unadjusted","adjusted")){
    design <- if(model=="unadjusted")~condition else if(age=="p12")~age+sex+condition else ~stratum+condition
    dds <- DESeqDataSetFromTximport(xx,m1,design)
    dds <- dds[rowSums(counts(dds))>=10,]
    dds <- DESeq(dds)
    r <- as.data.frame(results(dds,contrast=c("condition","mut","ctrl")))
    r$feature <- rownames(r)
    rs <- r[match(special,r$feature),]
    rs$feature <- special
    rs$stage <- age
    rs$model <- model
    rs$ci95_low_log2 <- rs$log2FoldChange - qnorm(.975)*rs$lfcSE
    rs$ci95_high_log2 <- rs$log2FoldChange + qnorm(.975)*rs$lfcSE
    summ[[paste(age,model)]] <- rs
  }
}
write_tsv(do.call(rbind,summ),paste0("salmon_",stage,"_isoform_group_results"))
sessionInfo()
