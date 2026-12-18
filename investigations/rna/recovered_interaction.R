#!/usr/bin/env Rscript
# research/investigations/rna/recovered_interaction.R
# Exploratory genotype-by-stage interaction using only genes reported in
# both historical workbook Output sheets and their inferred count grids.
# Distinct stages and releases may differ in filtering and processing.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
write_tsv <- function(x, name) {
  write.table(x, file.path(out,paste0(name,".tsv")), sep="\t",
              quote=FALSE,row.names=FALSE,na="NA")
}
read_counts <- function(label){
  read.delim(file.path(out,paste0(label,"_inferred_integer_counts.tsv")),
             row.names=1,check.names=FALSE)
}
adult <- read_counts("adult")
for(early_label in c("p12_tads","p12_early_modality")){
  young <- read_counts(early_label)
  common <- intersect(rownames(adult),rownames(young))
  a <- adult[common,]
  y <- young[common,]
  names(a) <- paste0("adult_",names(a))
  stopifnot(!any(names(y) %in% names(a)))
  counts <- cbind(y,a)
  meta <- data.frame(stage=factor(c(rep("early",ncol(y)),rep("adult",ncol(a))),
                                  levels=c("early","adult")),
                     condition=factor(ifelse(grepl("mut",names(counts)),"mut","ctrl"),
                                      levels=c("ctrl","mut")),
                     row.names=names(counts))
  stopifnot(identical(rownames(meta),names(counts)))
  dds <- DESeqDataSetFromMatrix(counts,meta,design=~stage*condition)
  dds <- DESeq(dds)
  print(resultsNames(dds))
  labels <- c(early_mut_vs_ctrl="condition_mut_vs_ctrl",
              ctrl_adult_vs_early="stage_adult_vs_early",
              genotype_age_interaction="stageadult.conditionmut")
  for(label in names(labels)){
    r <- as.data.frame(results(dds,name=labels[[label]]))
    r$gene_symbol <- rownames(r)
    r$ci95_low_log2 <- r$log2FoldChange-qnorm(.975)*r$lfcSE
    r$ci95_high_log2 <- r$log2FoldChange+qnorm(.975)*r$lfcSE
    write_tsv(r,paste0(early_label,"_recovered_joint_",label))
  }
  r <- as.data.frame(results(dds,
                              contrast=list(c("condition_mut_vs_ctrl","stageadult.conditionmut"))))
  r$gene_symbol <- rownames(r)
  r$ci95_low_log2 <- r$log2FoldChange-qnorm(.975)*r$lfcSE
  r$ci95_high_log2 <- r$log2FoldChange+qnorm(.975)*r$lfcSE
  write_tsv(r,paste0(early_label,"_recovered_joint_adult_mut_vs_ctrl"))
  write_tsv(data.frame(sample=colnames(counts),meta,normalized_size_factor=sizeFactors(dds)),
            paste0(early_label,"_recovered_joint_library_factors"))
}
sessionInfo()
