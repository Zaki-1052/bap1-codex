#!/usr/bin/env Rscript
# research/investigations/rna/match_early_libraries.R
# Use within-condition RNA fingerprints to map public early libraries to
# the old workbook IDs. The two workbook versions contain six unique mutant
# libraries; one is absent in the deposited 5-mutant cohort.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
write_tsv <- function(x,name){
 write.table(x,file.path(out,paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
x1 <- read.delim(file.path(out,"p12_tads_inferred_integer_counts.tsv"))
x2 <- read.delim(file.path(out,"p12_early_modality_inferred_integer_counts.tsv"))
ids <- intersect(x1$gene_symbol,x2$gene_symbol)
x1 <- x1[match(ids,x1$gene_symbol),]
x2 <- x2[match(ids,x2$gene_symbol),]
# The complete overlap was verified at the inferred integer grid level.
x1$young_mut_6 <- x2$mut_6_P12
old <- x1
names(old) <- sub("^young_","",names(old))
# Public Salmon output is the same gene annotation (vM10); symbol mapping
# is used only for fingerprints, and duplicate symbols are excluded.
annotation <- read.delim(file.path(out,"gencode_vM10_genes_bed_coordinates.tsv"))
annotation <- annotation[!duplicated(annotation$gene_symbol) &
                         !duplicated(annotation$gene_symbol,fromLast=TRUE),]
salmon <- read.delim(file.path(out,"salmon_p12_unadjusted_normalized_counts.tsv"))
meta <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
meta <- meta[meta$stage=="p12",]
stopifnot(all(meta$accession %in% names(salmon)))
gene_symbols <- annotation$gene_symbol[match(salmon$gene_id,annotation$gene_id)]
salmon$gene_symbol <- gene_symbols
common <- intersect(old$gene_symbol,salmon$gene_symbol)
old <- old[match(common,old$gene_symbol),]
salmon <- salmon[match(common,salmon$gene_symbol),]
stopifnot(identical(old$gene_symbol,salmon$gene_symbol))
results <- list()
for(group in c("ctrl","mut")){
  old_samples <- grep(paste0("^",group),names(old),value=TRUE)
  this_meta <- meta[meta$condition==group,]
  public_samples <- this_meta$accession
  assert_rows <- length(old_samples)==if(group=="ctrl")5 else 6
  stopifnot(assert_rows,length(public_samples)==5)
  xo <- as.matrix(old[,old_samples])
  xn <- as.matrix(salmon[,public_samples])
  sufficient <- rowMeans(xo)>50 & rowMeans(xn)>50
  xo <- log2(xo[sufficient,]+1)
  xn <- log2(xn[sufficient,]+1)
  # New quantification is one library smaller in mutants; per-gene
  # centering is still valid for identifying relative sample deviations.
  ro <- xo-rowMeans(xo)
  rn <- xn-rowMeans(xn)
  corrs <- cor(ro,rn)
  write_tsv(data.frame(old_library=rownames(corrs),corrs),
            paste0("p12_workbook_salmon_",group,"_fingerprint_correlations"))
  best_old <- apply(corrs,2,which.max)
  best_new <- apply(corrs,1,which.max)
  results[[group]] <- do.call(rbind,lapply(seq_along(best_old),function(i){
    sorted <- order(corrs[,i],decreasing=TRUE)
    candidate <- rownames(corrs)[best_old[i]]
    data.frame(condition=group,old_sample=candidate,accession=colnames(corrs)[i],
               n_genes=sum(sufficient),correlation=corrs[best_old[i],i],
               second_best=corrs[sorted[2],i],mutual_best=best_new[best_old[i]]==i)
  }))
}
mapping <- do.call(rbind,results)
mapping$public_name <- meta$public_name[match(mapping$accession,meta$accession)]
mapping$age_days <- meta$age_days[match(mapping$accession,meta$accession)]
mapping$sex <- meta$sex[match(mapping$accession,meta$accession)]
mapping$unique_old_match <- !duplicated(mapping$old_sample) &
                             !duplicated(mapping$old_sample,fromLast=TRUE)
write_tsv(mapping,"p12_workbook_salmon_library_matches")
cat("Unmatched old candidates",setdiff(setdiff(names(old),"gene_symbol"),mapping$old_sample),"\n")
