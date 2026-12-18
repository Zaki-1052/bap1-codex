#!/usr/bin/env Rscript
# research/investigations/rna/public_mapping_qc_summary.R
# Stage-specific relative transcriptome mapping metrics and matched covariate fit.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
q <- read.delim(file.path(out,"public_salmon_qc.tsv"))
m <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
m <- m[match(q$accession,m$accession),]
stopifnot(identical(q$accession,m$accession),nrow(q)==24,all(q$processed_pairs==q$archive_read_pairs),
          all(q$library_types=="ISR"),length(unique(q$n_transcripts))==1)
q$condition <- factor(q$condition,levels=c("ctrl","mut"))
q$sex <- factor(q$sex)
q$age <- factor(q$age_days)
q$stratum <- interaction(q$age_days,q$sex,m$birth_date,m$collection_date,drop=TRUE)
rows <- list()
for(stage in c("p12","adult")){
 d <- droplevels(q[q$stage==stage,])
 for(model in c("unadjusted","adjusted")){
  form <- if(model=="unadjusted")percent_mapped~condition else if(stage=="adult")percent_mapped~stratum+condition else percent_mapped~age+sex+condition
  fit <- lm(form,d)
  ci <- confint(fit,"conditionmut")
  rows[[paste(stage,model)]] <- data.frame(stage=stage,model=model,
    ctrl_mean_percent=mean(d$percent_mapped[d$condition=="ctrl"]),
    mut_mean_percent=mean(d$percent_mapped[d$condition=="mut"]),
    mutant_control_percentage_point_difference=unname(coef(fit)["conditionmut"]),
    ci95_low=ci[1],ci95_high=ci[2],pvalue=summary(fit)$coefficients["conditionmut",4])
 }
}
write.table(do.call(rbind,rows),file.path(out,"public_salmon_mapping_condition_summary.tsv"),
 sep="\t",quote=FALSE,row.names=FALSE)
