#!/usr/bin/env Rscript
# research/investigations/rna/dnmt3a_junction_summary.R
# Adult animal-level abundance of diagnostic spliced Dnmt3a RNA fragments.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
d <- read.delim(file.path(out,"dnmt3a_isoform_junctions_per_sample.tsv"))
f <- read.delim(file.path(out,"adult_te_size_factors.tsv"))
m <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
d$size_factor <- f$size_factor[match(d$sample,f$sample)]
d$birth_date <- m$birth_date[match(d$sample,m$public_name)]
d$collection_date <- m$collection_date[match(d$sample,m$public_name)]
stopifnot(!anyNA(d$size_factor),all(d$size_factor>0))
d$norm_long <- d$long_diagnostic_BAM_fragments/d$size_factor
d$norm_common <- d$shared_BAM_fragments/d$size_factor
d$condition <- factor(d$condition,levels=c("ctrl","mut"))
d$stratum <- interaction(d$age_days,d$sex,d$birth_date,d$collection_date,drop=TRUE)
result <- list()
for (response in c("norm_long","norm_common")){
  stopifnot(all(d[[response]]>0))
  d$x=log2(d[[response]])
  result[[response]] <- do.call(rbind,lapply(c("x~condition","x~stratum+condition"),function(form){
    fit=lm(as.formula(form),d)
    v=summary(fit)$coefficients["conditionmut",]
    ci=confint(fit,"conditionmut")
    data.frame(response=response,formula=form,n_ctrl=sum(d$condition=="ctrl"),
               n_mut=sum(d$condition=="mut"),
               ctrl_geometric_mean=exp(mean(log(d[[response]][d$condition=="ctrl"]))),
               mut_geometric_mean=exp(mean(log(d[[response]][d$condition=="mut"]))),
               log2FoldChange=unname(v["Estimate"]),lfcSE=unname(v["Std. Error"]),
               pvalue=unname(v["Pr(>|t|)"]),ci_low=ci[1],ci_high=ci[2])
  }))
}
write.table(do.call(rbind,result),file.path(out,"dnmt3a_junction_sensitivity.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
