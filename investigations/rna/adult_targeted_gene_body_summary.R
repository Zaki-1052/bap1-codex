#!/usr/bin/env Rscript
# research/investigations/rna/adult_targeted_gene_body_summary.R
# Targeted age/sex/date-stratified animal-level comparison of body and exon RNA counts.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
d <- read.delim(file.path(out,"adult_targeted_gene_body_counts.tsv"))
original <- read.delim(file.path(out,"adult_original_alignment_qc.tsv"))
size <- read.delim(file.path(out,"adult_te_size_factors.tsv"))
meta <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
d$sf <- size$size_factor[match(d$sample,size$sample)]
star <- original$STAR_unique_pairs
names(star) <- original$public_name
d$star_sf <- star[d$sample]/exp(mean(log(star)))
d$stratum <- interaction(d$age_days,d$sex,meta$birth_date[match(d$sample,meta$public_name)],
                          meta$collection_date[match(d$sample,meta$public_name)],drop=TRUE)
d$condition <- factor(d$condition,levels=c("ctrl","mut"))
features <- c("n_fragments_gene_body","n_exon_any_fragments","n_intronic_only_fragments","n_spliced_fragments")
rows <- list()
for(gene in unique(d$gene_symbol)){
  m <- droplevels(d[d$gene_symbol==gene,])
  for(norm in c("sf","star_sf")){
    for(feature in c(features,"intronic_to_exonic_ratio")){
      if(feature=="intronic_to_exonic_ratio"){
        if(mean(m$n_intronic_only_fragments)<10||mean(m$n_exon_any_fragments)<10)next
        m$y <- log2((m$n_intronic_only_fragments+.5)/(m$n_exon_any_fragments+.5))
        abundance <- NA_real_
      }else{
        if(mean(m[[feature]])<5)next
        m$y <- log2(m[[feature]]/m[[norm]]+.5)
        abundance <- mean(m[[feature]])
      }
      fit <- lm(y~stratum+condition,m)
      ci <- confint(fit,"conditionmut")
      rows[[paste(gene,norm,feature)]] <- data.frame(gene_symbol=gene,normalization=norm,
        feature=feature,mean_raw_fragments=abundance,
        log2_effect=unname(coef(fit)["conditionmut"]),ci95_low=ci[1],ci95_high=ci[2],
        pvalue=summary(fit)$coefficients["conditionmut",4])
    }
  }
}
write.table(do.call(rbind,rows),file.path(out,"adult_targeted_gene_body_effects.tsv"),
            sep="\t",row.names=FALSE,quote=FALSE,na="NA")
