#!/usr/bin/env Rscript
# research/investigations/rna/te_age_adjusted.R
# Sensitivity of adult RNA effects to biological age, sex and collection
# metadata. A stratum consists of animals sharing age and sex (and the
# observed collection and birth dates); no exact pair/litter model is assumed.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
rna_data <- args[1]
out <- args[2]
write_tsv <- function(x, name) {
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA")
}
counts <- read.delim(file.path(rna_data, "TE_analysis/260530_results/TE_analysis.cntTable"),
                     row.names = 1, check.names = FALSE)
samples <- sub(".*(RNAseqLate(Ctrl|Mut)[0-9]+)_Aligned.*", "\\1", names(counts))
stopifnot(!anyDuplicated(samples))
names(counts) <- samples
meta <- read.delim(file.path(out, "public_rnaseq_biology.tsv"))
meta <- meta[match(samples, meta$public_name), ]
stopifnot(!anyNA(meta$public_name), all(meta$stage == "adult"),
          all(meta$condition == ifelse(grepl("Mut", samples), "mut", "ctrl")))
meta$condition <- relevel(factor(meta$condition), "ctrl")
meta$stratum <- interaction(meta$age_days, meta$sex, meta$collection_date,
                               meta$birth_date, drop = TRUE)
rownames(meta) <- meta$public_name
print(table(meta$stratum, meta$condition))
stopifnot(all(table(meta$stratum, meta$condition)[,1] == table(meta$stratum, meta$condition)[,2]))
dds <- DESeqDataSetFromMatrix(round(counts[rowSums(counts) >= 10, ]), meta,
                              design = ~stratum + condition)
dds <- DESeq(dds)
result <- as.data.frame(results(dds, contrast = c("condition", "mut", "ctrl")))
annotation <- read.delim(file.path(out, "gencode_vM10_genes_bed_coordinates.tsv"))
annotation <- annotation[annotation$gene_id %in% rownames(counts), ]
stat <- result[match(annotation$gene_id, rownames(result)), ]
rownames(stat) <- rownames(annotation)
stat$ci95_low_log2 <- stat$log2FoldChange - qnorm(.975) * stat$lfcSE
stat$ci95_high_log2 <- stat$log2FoldChange + qnorm(.975) * stat$lfcSE
genes <- cbind(annotation, stat)
write_tsv(genes, "adult_te_age_sex_adjusted_genes")
targets <- read.delim(file.path(out, "candidate_gene_list.tsv"))
write_tsv(genes[genes$gene_symbol %in% targets$gene_symbol, ], "adult_te_age_sex_adjusted_candidates")
sessionInfo()
