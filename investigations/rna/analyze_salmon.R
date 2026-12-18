#!/usr/bin/env Rscript
# research/investigations/rna/analyze_salmon.R
# Independent transcriptome quantification of public bulk cerebellar nuclear RNA.
# Gene-level DESeq2 receives tximport counts and gene-specific length offsets.
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
out <- args[1]
quant_dir <- args[2]
selected_stage <- args[3] # Full p12/adult/all, or partial original-FASTQ sensitivity.
stopifnot(selected_stage %in% c("p12","adult","all","p12_original_only","p12_no_largest"))
write_tsv <- function(x, name) {
  write.table(x, file.path(out,paste0(name,".tsv")), sep="\t",
              quote=FALSE,row.names=FALSE,na="NA")
}
meta <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
if(selected_stage == "p12_original_only"){
  sources <- read.delim(file.path(out,"public_rnaseq_samples.tsv"))
  original_early <- sources$accession[sources$route=="public_original_fastq" & sources$stage=="p12"]
  meta <- meta[meta$accession %in% original_early,]
}else if(selected_stage=="p12_no_largest"){
  sources <- read.delim(file.path(out,"public_rnaseq_samples.tsv"))
  early <- sources[sources$stage=="p12",]
  largest <- early$accession[which.max(early$read_count)]
  stopifnot(largest=="SRR37101592")
  meta <- meta[meta$stage=="p12" & meta$accession!=largest,]
}else if(selected_stage != "all") meta <- meta[meta$stage == selected_stage,]
rownames(meta) <- meta$accession
meta$condition <- factor(meta$condition, levels=c("ctrl","mut"))
meta$stage <- factor(meta$stage, levels=c("p12","adult"))
meta$sex <- factor(meta$sex)
meta$age <- factor(meta$age_days)
meta$stratum <- interaction(meta$age,meta$sex,meta$birth_date,
                            meta$collection_date,drop=TRUE)
files <- setNames(file.path(quant_dir,meta$accession,"quant.sf"),meta$accession)
stopifnot(all(file.exists(files)))
annotation <- read.delim(file.path(out,"gencode_vM10_genes_bed_coordinates.tsv"))
tx2gene <- read.delim(file.path(out,"gencode_vM10_transcript_gene.tsv"))
stopifnot(!anyDuplicated(tx2gene$transcript_id),!anyDuplicated(annotation$gene_id))
txsets <- lapply(files, function(f) read.delim(f)[,"Name"])
stopifnot(all(vapply(txsets, function(x) identical(x,txsets[[1]]),logical(1))),
          all(txsets[[1]] %in% tx2gene$transcript_id))
cat("Transcript index:",length(txsets[[1]]),"entries, annotation:",nrow(tx2gene),"transcripts\n")
txi <- tximport(files,type="salmon",tx2gene=tx2gene[,c("transcript_id","gene_id")],
                countsFromAbundance="no")
stopifnot(identical(rownames(txi$counts),rownames(txi$abundance)),
          identical(rownames(txi$length),rownames(txi$counts)),
          identical(colnames(txi$counts),meta$accession))
write_matrix <- function(x, name) {
  gene_ids <- rownames(x)
  write_tsv(data.frame(gene_id=gene_ids,x,check.names=FALSE),name)
}
write_matrix(txi$counts,paste0("salmon_",selected_stage,"_estimated_gene_fragments"))
write_matrix(txi$abundance,paste0("salmon_",selected_stage,"_gene_tpm"))
write_matrix(txi$length,paste0("salmon_",selected_stage,"_gene_effective_lengths"))

# Fit stage-specific models. ~condition is directly comparable to genotype
# results from the previous analyses. Metadata-adjusted fits are sensitivity
# estimates because the original design/covariates are incompletely documented.
fit <- function(m, design) {
  txsub <- txi
  for(field in c("counts","abundance","length")) {
    txsub[[field]] <- txi[[field]][,m$accession,drop=FALSE]
  }
  dds <- DESeqDataSetFromTximport(txsub,m,design)
  dds <- dds[rowSums(counts(dds)) >= 10,]
  stopifnot(qr(model.matrix(design,data=m))$rank==ncol(model.matrix(design,data=m)))
  DESeq(dds)
}
save_results <- function(res,label) {
  r <- as.data.frame(res)
  # Retain rows for all original annotated GENCODE gene IDs, including features
  # that could not be quantified or were removed by the low-count filter.
  stats <- r[match(annotation$gene_id,rownames(r)),]
  rownames(stats) <- rownames(annotation)
  stats$ci95_low_log2 <- stats$log2FoldChange-qnorm(.975)*stats$lfcSE
  stats$ci95_high_log2 <- stats$log2FoldChange+qnorm(.975)*stats$lfcSE
  stats$gene_in_transcript_index <- annotation$gene_id %in% rownames(txi$counts)
  stats$in_model <- annotation$gene_id %in% rownames(res)
  write_tsv(cbind(annotation,stats),label)
}
for(stage in intersect(c("p12","adult"),as.character(unique(meta$stage)))) {
  m <- droplevels(meta[meta$stage==stage,])
  if(selected_stage=="p12_original_only"){
    stopifnot(identical(as.integer(table(m$condition)),c(5L,3L)))
  }else if(selected_stage=="p12_no_largest"){
    stopifnot(identical(as.integer(table(m$condition)),c(5L,4L)))
  }else{
    stopifnot(all(table(m$condition)==if(stage=="adult") 7 else 5))
  }
  prefix <- if(selected_stage %in% c("p12_original_only","p12_no_largest")) {
    paste0("salmon_",selected_stage)
  }else if(selected_stage=="all" && stage=="p12"){
    # Preserve the separately imported full P11/P12 run. tximport's length
    # imputations for zero-abundance genes can depend on available samples.
    "salmon_p12_all_import"
  }else paste0("salmon_",stage)
  for(model in c("unadjusted","adjusted")) {
    formula <- if(model=="unadjusted") ~condition else {
      if(stage=="adult") ~stratum+condition else ~age+sex+condition
    }
    cat("Model",stage,model,deparse(formula),"\n")
    print(m[,c("accession","condition","age_days","sex","stratum")])
    dds <- fit(m,formula)
    save_results(results(dds,contrast=c("condition","mut","ctrl")),
                 paste0(prefix,"_",model,"_genes"))
    normalized <- counts(dds,normalized=TRUE)
    write_matrix(normalized,paste0(prefix,"_",model,"_normalized_counts"))
  }
}

if(selected_stage=="all"){
  dds <- fit(meta,~stage*condition)
  write_matrix(counts(dds,normalized=TRUE),"salmon_joint_unadjusted_normalized_counts")
  print(resultsNames(dds))
  save_results(results(dds,name="stageadult.conditionmut"),
               "salmon_joint_unadjusted_genotype_age_interaction")
  save_results(results(dds,name="condition_mut_vs_ctrl"),
               "salmon_joint_unadjusted_early_genotype")
  save_results(results(dds,contrast=list(c("condition_mut_vs_ctrl","stageadult.conditionmut"))),
               "salmon_joint_unadjusted_adult_genotype")
  save_results(results(dds,name="stage_adult_vs_p12"),
               "salmon_joint_unadjusted_ctrl_adult_vs_early")
  # Age, sex, and collection strata are nested within stage. An adult-mutant
  # indicator lets us estimate the genotype-by-stage interaction directly
  # while allowing a separate baseline within each biological stratum.
  meta$adult_mutant <- as.integer(meta$stage=="adult" & meta$condition=="mut")
  dds <- fit(meta,~stratum+condition+adult_mutant)
  print(resultsNames(dds))
  save_results(results(dds,name="adult_mutant"),
               "salmon_joint_adjusted_genotype_age_interaction")
  save_results(results(dds,name="condition_mut_vs_ctrl"),
               "salmon_joint_adjusted_early_genotype")
  save_results(results(dds,contrast=list(c("condition_mut_vs_ctrl","adult_mutant"))),
               "salmon_joint_adjusted_adult_genotype")
  # Estimating a common genotype coefficient across both stages is a
  # targeted sensitivity when stage-specific estimates agree. Interpret
  # alongside the direct interaction and its uncertainty.
  dds <- fit(meta,~stratum+condition)
  save_results(results(dds,name="condition_mut_vs_ctrl"),
               "salmon_joint_adjusted_common_genotype")
}
sessionInfo()
