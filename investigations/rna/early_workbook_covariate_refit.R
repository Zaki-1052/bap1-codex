#!/usr/bin/env Rscript
# research/investigations/rna/early_workbook_covariate_refit.R
# Sensitivity of released early gene effects to sex and collection day.
# Uses the inferred count grid and size factors of each released subset,
# which cannot reproduce missing original features or full dispersion fit.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
factors <- read.delim(file.path(out,"workbook_inferred_size_factors.tsv"))
sex <- read.delim(file.path(out,"workbook_sex_rna_checks.tsv"))
results_list <- list()
for(label in c("p12_tads","p12_early_modality")){
  count <- read.delim(file.path(out,paste0(label,"_inferred_integer_counts.tsv")),
                      row.names=1,check.names=FALSE)
  fc <- factors[factors$contrast==label,]
  sf <- fc$inferred_size_factor[match(names(count),fc$sample)]
  s <- sex[sex$source==label,]
  m <- s[match(names(count),s$workbook_sample),]
  stopifnot(all(m$workbook_sample==names(count)),!anyNA(sf))
  m$condition <- factor(ifelse(grepl("mut",m$workbook_sample),"mut","ctrl"),levels=c("ctrl","mut"))
  m$sex <- factor(m$rna_inferred_sex)
  m$age <- factor(m$metadata_age_days)
  rownames(m) <- m$workbook_sample
  designs <- list(genotype_only=~condition,sex_adjusted=~sex+condition)
  # Public library match via concordant sex, depth and ordering is strongly
  # supported in tads but awaits expression fingerprints. The alternate
  # release contains an omitted public mutant and cannot assign its age.
  if(label=="p12_tads" && all(tolower(m$sex_matches_proposed_metadata)=="true")){
    designs$sex_age_provisional_match <- ~sex+age+condition
  }
  for(model in names(designs)){
    design <- designs[[model]]
    dds <- DESeqDataSetFromMatrix(count,m,design)
    sizeFactors(dds) <- sf
    dds <- DESeq(dds)
    res <- as.data.frame(results(dds,contrast=c("condition","mut","ctrl")))
    res$gene_symbol <- rownames(res)
    res$ci95_low_log2 <- res$log2FoldChange-qnorm(.975)*res$lfcSE
    res$ci95_high_log2 <- res$log2FoldChange+qnorm(.975)*res$lfcSE
    write.table(res,file.path(out,paste0(label,"_",model,"_released_subset_genes.tsv")),
                row.names=FALSE,quote=FALSE,sep="\t",na="NA")
    if(model=="genotype_only"){
      old <- read.delim(file.path(out,paste0(label,"_genes.tsv")))
      y <- old[match(res$gene_symbol,old$gene_symbol),]
      cat(label,"original/reconstructed lfc correlation",
          cor(y$log2FoldChange,res$log2FoldChange,use="complete.obs"),
          "median lfc abs diff",median(abs(y$log2FoldChange-res$log2FoldChange),na.rm=TRUE),"\n")
    }
  }
}
sessionInfo()
